"""Trim and numerical linearisation of the nonlinear model."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from .dynamics import Plant, Controls, NX, IDX, euler_to_quat, quat_to_dcm
from .atmosphere import isa

ZERO3 = np.zeros(3)


@dataclass
class Trim:
    Va: float
    h: float
    gamma: float
    alpha: float
    theta: float
    de: float
    throttle: float
    x: np.ndarray
    u: Controls
    residual: float


def _state(plant: Plant, Va, h, alpha, beta, phi, theta, psi, p, q, r, de, da, dr, thr):
    x = np.zeros(NX)
    x[IDX["pos"]] = [0.0, 0.0, -h]
    x[IDX["vel"]] = Va * np.array([math.cos(alpha) * math.cos(beta), math.sin(beta),
                                   math.sin(alpha) * math.cos(beta)])
    x[IDX["quat"]] = euler_to_quat(phi, theta, psi)
    x[IDX["rate"]] = [p, q, r]
    x[13], x[14], x[15], x[16], x[17] = de, da, dr, thr, alpha
    return x


def trim_level(plant: Plant, Va: float, h: float, gamma: float = 0.0,
               flap_deg: float = 0.0, gear_down: bool = False) -> Trim:
    """Steady, wings-level flight at airspeed Va, altitude h, path angle gamma."""

    def res(z):
        alpha, de, thr = z
        theta = alpha + gamma
        x = _state(plant, Va, h, alpha, 0, 0, theta, 0, 0, 0, 0, de, 0, 0, thr)
        u = Controls(de=de, throttle=thr, flap_deg=flap_deg, gear_down=gear_down)
        dx = plant.derivative(x, u, ZERO3, ZERO3)
        return np.array([dx[3], dx[5], dx[11] * 10.0])

    sol = least_squares(res, [0.02, 0.0, 0.3], bounds=([-0.3, -0.45, 0.0], [0.4, 0.3, 1.0]),
                        xtol=1e-12, ftol=1e-12)
    alpha, de, thr = sol.x
    theta = alpha + gamma
    x = _state(plant, Va, h, alpha, 0, 0, theta, 0, 0, 0, 0, de, 0, 0, thr)
    u = Controls(de=de, throttle=thr, flap_deg=flap_deg, gear_down=gear_down)
    plant.derivative(x, u, ZERO3, ZERO3, record=True)
    return Trim(Va, h, gamma, alpha, theta, de, thr, x, u, float(np.linalg.norm(sol.fun)))


# ---------------------------------------------------------------- linearise
LON = ["u", "w", "q", "theta", "h"]
LAT = ["v", "p", "r", "phi", "psi"]


def _euler_derivative(plant: Plant, xe, ue, flap_deg, gear_down):
    """f(x_e, u_e) with x_e = [u v w p q r phi theta psi h], u_e = [de da dr thr].

    Actuator and engine lags are removed (surfaces at their commanded value),
    which is the standard plant for autopilot design.
    """
    u_, v_, w_, p, q, r, phi, theta, psi, h = xe
    de, da, dr, thr = ue
    x = np.zeros(NX)
    x[IDX["pos"]] = [0, 0, -h]
    x[IDX["vel"]] = [u_, v_, w_]
    x[IDX["quat"]] = euler_to_quat(phi, theta, psi)
    x[IDX["rate"]] = [p, q, r]
    x[13], x[14], x[15], x[16] = de, da, dr, thr
    x[17] = math.atan2(w_, u_)                  # alpha_f = alpha -> no alpha-dot here
    u = Controls(de=de, da=da, dr=dr, throttle=thr, flap_deg=flap_deg, gear_down=gear_down)
    dx = plant.derivative(x, u, ZERO3, ZERO3)
    # alpha-dot terms: Z_adot, M_adot handled in linearise() explicitly
    sph, cph, tth, cth = math.sin(phi), math.cos(phi), math.tan(theta), math.cos(theta)
    phid = p + tth * (q * sph + r * cph)
    thd = q * cph - r * sph
    psid = (q * sph + r * cph) / cth
    hd = -dx[2]
    return np.array([dx[3], dx[4], dx[5], dx[10], dx[11], dx[12], phid, thd, psid, hd])


def linearise(plant: Plant, tr: Trim, eps=1e-5):
    """Central-difference Jacobians; returns full and decoupled matrices.

    The alpha-dot derivatives make the full model implicit,
        E xdot = A x + B u,  with E = I except  E[w,w] = 1 - Z_wdot,
        E[q,w] = -M_wdot,
    which is solved as  xdot = E^-1 A x + E^-1 B u.
    """
    Va = tr.Va
    xe0 = np.array([*tr.x[3:6], 0, 0, 0, 0, tr.theta, 0, tr.h])
    ue0 = np.array([tr.de, 0, 0, tr.throttle])
    f = lambda xe, ue: _euler_derivative(plant, xe, ue, tr.u.flap_deg, tr.u.gear_down)
    n, m = len(xe0), len(ue0)
    A, B = np.zeros((n, n)), np.zeros((n, m))
    for i in range(n):
        d = np.zeros(n); d[i] = eps
        A[:, i] = (f(xe0 + d, ue0) - f(xe0 - d, ue0)) / (2 * eps)
    for j in range(m):
        d = np.zeros(m); d[j] = eps
        B[:, j] = (f(xe0, ue0 + d) - f(xe0, ue0 - d)) / (2 * eps)
    # alpha-dot (w-dot) contributions
    aero = plant.aero
    _, _, rho, _ = isa(tr.h)
    qbar = 0.5 * rho * Va ** 2
    mass = plant.mass(tr.x)
    c = aero.c
    Zwd = -qbar * aero.S * aero.m["CLad"] * c / (2 * Va) / Va / mass
    Mwd = qbar * aero.S * c * aero.m["Cmad"] * c / (2 * Va) / Va
    E = np.eye(n)
    E[2, 2] -= Zwd * math.cos(tr.alpha)
    E[4, 2] -= Mwd / plant.J[1, 1]
    Ei = np.linalg.inv(E)
    A, B = Ei @ A, Ei @ B
    # index maps (x_e order: u v w p q r phi theta psi h)
    il = [0, 2, 4, 7, 9]
    ia = [1, 3, 5, 6, 8]
    return dict(A=A, B=B, A_lon=A[np.ix_(il, il)], B_lon=B[np.ix_(il, [0, 3])],
                A_lat=A[np.ix_(ia, ia)], B_lat=B[np.ix_(ia, [1, 2])], xe0=xe0, ue0=ue0)


def modes(A: np.ndarray):
    """Eigenvalues with natural frequency, damping ratio, period and time constant."""
    out = []
    for lam in np.linalg.eigvals(A):
        wn = abs(lam)
        zeta = -lam.real / wn if wn > 1e-9 else float("nan")
        out.append(dict(eig=complex(lam), wn=wn, zeta=zeta,
                        period=2 * math.pi / abs(lam.imag) if abs(lam.imag) > 1e-9 else None,
                        tau=-1 / lam.real if abs(lam.imag) < 1e-9 and abs(lam.real) > 1e-9 else None,
                        t_half_or_double=math.log(2) / abs(lam.real) if abs(lam.real) > 1e-9 else None))
    return out
