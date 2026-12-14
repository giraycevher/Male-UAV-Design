"""Successive-loop-closure autopilot (Beard & McLain, *Small Unmanned Aircraft*,
Ch. 6), designed from the derivative database at the cruise condition.

Loops (inner -> outer)
    roll attitude      phi    -> aileron          PD   (+ integrator)
    course             chi    -> roll command     PI
    yaw damper         r      -> rudder           washout + P  (gain from a root-locus sweep)
    pitch attitude     theta  -> elevator         PD
    altitude           h      -> pitch command    PI
    airspeed (thr)     Va     -> throttle         PI
    airspeed (pitch)   Va     -> pitch command    PI   (climb / descent)

Every gain follows from a second-order transfer-function approximation and a
chosen natural frequency and damping ratio; the derivation is in
``docs/05_autopilot.md``.  Inner-loop gains are scheduled with dynamic
pressure,  k(qbar) = k_design * qbar_design / qbar , so that the loop
bandwidths stay close to their design values at take-off and landing.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, asdict

import numpy as np

from .atmosphere import isa, G0

D2R = math.pi / 180


@dataclass
class TFCoeffs:
    a_phi1: float
    a_phi2: float
    a_th1: float
    a_th2: float
    a_th3: float
    a_V1: float
    a_V2: float
    qbar: float
    Va: float


def tf_coefficients(plant, trim, lin) -> TFCoeffs:
    """Transfer-function coefficients from the derivatives (Beard & McLain eq. 5.x)."""
    m = plant.aero.m
    S, b, c = plant.aero.S, plant.aero.b, plant.aero.c
    _, _, rho, _ = isa(trim.h)
    Va = trim.Va
    qbar = 0.5 * rho * Va ** 2
    J = plant.J
    Jx, Jz, Jxz = J[0, 0], J[2, 2], -J[0, 2]
    Gam = Jx * Jz - Jxz ** 2
    G3, G4 = Jz / Gam, Jxz / Gam
    Cpp = G3 * m["Clp"] + G4 * m["Cnp"]
    Cpda = G3 * m["Clda"] + G4 * m["Cnda"]
    a_phi1 = -qbar * S * b * Cpp * b / (2 * Va)
    a_phi2 = qbar * S * b * Cpda
    k = qbar * S * c / J[1, 1]
    a_th1 = -k * m["Cmq"] * c / (2 * Va)
    a_th2 = -k * m["Cma"]
    a_th3 = k * m["Cmde"]
    # airspeed: Va_dot = -a_V1 Va + a_V2 dt + ...  (from the linear model)
    a_V1 = -lin["A_lon"][0, 0]
    a_V2 = lin["B_lon"][0, 1]
    return TFCoeffs(a_phi1, a_phi2, a_th1, a_th2, a_th3, a_V1, a_V2, qbar, Va)


@dataclass
class Gains:
    kp_phi: float
    kd_phi: float
    ki_phi: float
    kp_chi: float
    ki_chi: float
    k_yd: float
    tau_yd: float
    kp_th: float
    kd_th: float
    K_th_dc: float
    kp_h: float
    ki_h: float
    kp_V: float
    ki_V: float
    kp_V2: float
    ki_V2: float
    qbar_design: float
    design: dict


def design_gains(tf: TFCoeffs, Vg: float, choices: dict | None = None) -> Gains:
    """Pole placement for each loop.  ``choices`` overrides the defaults."""
    ch = dict(wn_phi=5.0, zeta_phi=0.9, W_chi=10.0, zeta_chi=0.85,
              wn_th=5.0, zeta_th=0.8, W_h=18.0, zeta_h=0.9,
              wn_V=0.12, zeta_V=1.0, W_V2=20.0, zeta_V2=0.9,
              k_yd=0.8, tau_yd=1.0)
    ch.update(choices or {})
    # roll:  phi/da = a_phi2 / (s (s + a_phi1))
    #   closed loop: s^2 + (a_phi1 + a_phi2 kd) s + a_phi2 kp = 0
    kp_phi = ch["wn_phi"] ** 2 / tf.a_phi2
    kd_phi = max((2 * ch["zeta_phi"] * ch["wn_phi"] - tf.a_phi1) / tf.a_phi2, 0.0)
    ki_phi = 0.05 * kp_phi
    # course: chi/phi_c ~ (g/Vg) / s   with the roll loop ~ 1
    wn_chi = ch["wn_phi"] / ch["W_chi"]
    kp_chi = 2 * ch["zeta_chi"] * wn_chi * Vg / G0
    ki_chi = wn_chi ** 2 * Vg / G0
    # pitch: theta/de = a_th3 / (s^2 + a_th1 s + a_th2)
    #   closed loop: s^2 + (a_th1 + kd a_th3) s + (a_th2 + kp a_th3) = 0
    kp_th = (ch["wn_th"] ** 2 - tf.a_th2) / tf.a_th3
    kd_th = (2 * ch["zeta_th"] * ch["wn_th"] - tf.a_th1) / tf.a_th3
    K_th_dc = kp_th * tf.a_th3 / (tf.a_th2 + kp_th * tf.a_th3)
    # altitude: h/theta ~ Va / s
    wn_h = ch["wn_th"] / ch["W_h"]
    ki_h = wn_h ** 2 / (K_th_dc * tf.Va)
    kp_h = 2 * ch["zeta_h"] * wn_h / (K_th_dc * tf.Va)
    # airspeed with throttle: Va/dt = a_V2 / (s + a_V1)
    kp_V = (2 * ch["zeta_V"] * ch["wn_V"] - tf.a_V1) / tf.a_V2
    ki_V = ch["wn_V"] ** 2 / tf.a_V2
    # airspeed with pitch: Va/theta_c ~ -K_th_dc g / (s + a_V1)
    wn_V2 = ch["wn_th"] / ch["W_V2"]
    kp_V2 = (tf.a_V1 - 2 * ch["zeta_V2"] * wn_V2) / (K_th_dc * G0)
    ki_V2 = -wn_V2 ** 2 / (K_th_dc * G0)
    return Gains(kp_phi, kd_phi, ki_phi, kp_chi, ki_chi, ch["k_yd"], ch["tau_yd"],
                 kp_th, kd_th, K_th_dc, kp_h, ki_h, kp_V, ki_V, kp_V2, ki_V2,
                 tf.qbar, dict(ch, tf=asdict(tf)))


class PI:
    """PI with output saturation and conditional-integration anti-windup."""

    def __init__(self, kp, ki, lo, hi):
        self.kp, self.ki, self.lo, self.hi = kp, ki, lo, hi
        self.i = 0.0

    def reset(self, out=0.0, ff=0.0):
        """Bumpless transfer: preload the integrator so the output equals ``out``."""
        self.i = (out - ff) / self.ki if self.ki else 0.0

    def __call__(self, err, dt, ff=0.0, scale=1.0):
        u = ff + scale * (self.kp * err + self.ki * self.i)
        # integrate only while unsaturated or when integration pulls u back
        # inside the limits (the sign of ki matters: some loops have ki < 0)
        di = self.ki * err
        if self.lo < u < self.hi or (u >= self.hi and di < 0) or (u <= self.lo and di > 0):
            self.i += err * dt
        return min(max(u, self.lo), self.hi)


def wrap(a):
    return (a + math.pi) % (2 * math.pi) - math.pi


class Autopilot:
    """Low-level loops.  Outer logic (modes, guidance) lives in ``mission.py``."""

    def __init__(self, g: Gains, de_trim=0.0):
        self.g = g
        self.de_trim = de_trim
        self.roll_i = 0.0
        self.chi = PI(g.kp_chi, g.ki_chi, -30 * D2R, 30 * D2R)
        self.alt = PI(g.kp_h, g.ki_h, -12 * D2R, 18 * D2R)
        self.spd_thr = PI(g.kp_V, g.ki_V, 0.0, 1.0)
        self.spd_pitch = PI(g.kp_V2, g.ki_V2, -15 * D2R, 18 * D2R)
        self.yd_state = 0.0

    def sched(self, qbar):
        return min(max(self.g.qbar_design / max(qbar, 30.0), 0.5), 3.0)

    def roll(self, phi_c, phi, p, qbar, dt):
        s = self.sched(qbar)
        e = phi_c - phi
        self.roll_i = min(max(self.roll_i + e * dt, -0.3), 0.3)
        return s * (self.g.kp_phi * e + self.g.ki_phi * self.roll_i - self.g.kd_phi * p)

    def course(self, chi_c, chi, dt, bank_limit):
        self.chi.lo, self.chi.hi = -bank_limit, bank_limit
        return self.chi(wrap(chi_c - chi), dt)

    def yaw_damper(self, r, qbar, dt):
        # washout  r_hp = tau s / (tau s + 1) r   -> state form
        tau = self.g.tau_yd
        r_hp = r - self.yd_state
        self.yd_state += dt * r_hp / tau
        # Cn_dr < 0: a positive (TE-left) rudder yaws the nose left, so
        # damping a positive yaw rate needs a positive deflection.
        return self.sched(qbar) * self.g.k_yd * r_hp

    def pitch(self, theta_c, theta, q, qbar, de_ff=None):
        s = self.sched(qbar)
        ff = self.de_trim if de_ff is None else de_ff
        return ff + s * (self.g.kp_th * (theta_c - theta) - self.g.kd_th * q)
