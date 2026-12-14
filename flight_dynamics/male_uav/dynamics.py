"""Six-degree-of-freedom rigid-body flight model (flat, non-rotating Earth).

State vector  x  (see ``IDX``):
    pn, pe, pd          position in the NED frame                      [m]
    u, v, w             velocity relative to the Earth, body axes      [m/s]
    q0, q1, q2, q3      attitude quaternion (body -> NED)
    p, q, r             body angular rates                            [rad/s]
    de, da, dr          control-surface deflections (actuator states) [rad]
    pwr                 engine power fraction (first-order lag)
    alpha_f             filtered angle of attack (for alpha-dot)      [rad]
    fuel                fuel burnt                                    [kg]

Equations (Stevens, Lewis & Johnson, *Aircraft Control and Simulation*):
    m (dV/dt + w x V) = F_aero + F_thrust + F_gear + m R^T g
    J dw/dt + w x J w  = M_aero + M_thrust + M_gear
    dq/dt = 1/2 q (x) [0, w]
    dp/dt = R V
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .aircraft import (Aircraft, NOSE_GEAR_X, MAIN_GEAR_X, MAIN_GEAR_TRACK,
                       GEAR_AXIS_HEIGHT)
from .aerodynamics import Aerodynamics
from .atmosphere import isa, G0
from . import propulsion as prop

IDX = dict(pos=slice(0, 3), vel=slice(3, 6), quat=slice(6, 10), rate=slice(10, 13),
           de=13, da=14, dr=15, pwr=16, alpha_f=17, fuel=18)
NX = 19
D2R = math.pi / 180.0


# ----------------------------------------------------------------- quaternions
def quat_to_dcm(q):
    """Body -> NED rotation matrix R(q)."""
    q0, q1, q2, q3 = q
    return np.array([
        [q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3]])


def euler_to_quat(phi, theta, psi):
    cph, sph = math.cos(phi / 2), math.sin(phi / 2)
    cth, sth = math.cos(theta / 2), math.sin(theta / 2)
    cps, sps = math.cos(psi / 2), math.sin(psi / 2)
    return np.array([cph*cth*cps + sph*sth*sps, sph*cth*cps - cph*sth*sps,
                     cph*sth*cps + sph*cth*sps, cph*cth*sps - sph*sth*cps])


def quat_to_euler(q):
    q0, q1, q2, q3 = q
    phi = math.atan2(2*(q0*q1 + q2*q3), 1 - 2*(q1*q1 + q2*q2))
    theta = math.asin(max(-1.0, min(1.0, 2*(q0*q2 - q1*q3))))
    psi = math.atan2(2*(q0*q3 + q1*q2), 1 - 2*(q2*q2 + q3*q3))
    return phi, theta, psi


# ------------------------------------------------------------------- settings
@dataclass
class ActuatorLimits:
    de: tuple = (-25 * D2R, 15 * D2R)      # TE up (nose up) is negative
    da: tuple = (-25 * D2R, 25 * D2R)
    dr: tuple = (-25 * D2R, 25 * D2R)
    tau: float = 0.05                       # servo time constant [s]
    rate: float = 60 * D2R                  # servo rate limit [rad/s]
    tau_engine: float = 0.8


@dataclass
class Controls:
    de: float = 0.0
    da: float = 0.0
    dr: float = 0.0
    throttle: float = 0.0
    flap_deg: float = 0.0
    gear_down: bool = True
    brake: float = 0.0
    steer: float = 0.0          # nose-wheel steering angle [rad]


@dataclass
class GearLeg:
    name: str
    r_b: np.ndarray             # contact point, body axes [m]
    k: float
    c: float
    steerable: bool = False
    braked: bool = False


@dataclass
class Plant:
    ac: Aircraft = field(default_factory=Aircraft)
    aero: Aerodynamics = field(default_factory=Aerodynamics)
    lim: ActuatorLimits = field(default_factory=ActuatorLimits)
    mu_roll: float = 0.025
    mu_brake: float = 0.40
    mu_side: float = 0.70
    tau_alpha: float = 0.05

    def __post_init__(self):
        mp = self.ac.mp
        self.m0 = mp.mass
        self.J = mp.inertia.copy()
        self.Jinv = np.linalg.inv(self.J)
        self.z_thrust = mp.cg[2]                 # thrust line on the fuselage axis
        W = self.m0 * G0
        zb = GEAR_AXIS_HEIGHT + mp.cg[2]         # wheel contact below the CG
        x_cg = mp.cg[0]
        wb = MAIN_GEAR_X - NOSE_GEAR_X
        f_nose = (MAIN_GEAR_X - x_cg) / wb
        defl = 0.05
        self.defl = defl
        kn, km = f_nose * W / defl, 0.5 * (1 - f_nose) * W / defl
        cn = 2 * 0.6 * math.sqrt(kn * f_nose * self.m0)
        cm = 2 * 0.6 * math.sqrt(km * 0.5 * (1 - f_nose) * self.m0)
        # static compression is built into the geometry: the contact points
        # sit 'defl' below the ground when the struts are unloaded
        self.gear = [
            GearLeg("nose", np.array([x_cg - NOSE_GEAR_X, 0.0, zb + defl]), kn, cn, steerable=True),
            GearLeg("left", np.array([x_cg - MAIN_GEAR_X, -MAIN_GEAR_TRACK / 2, zb + defl]), km, cm, braked=True),
            GearLeg("right", np.array([x_cg - MAIN_GEAR_X, MAIN_GEAR_TRACK / 2, zb + defl]), km, cm, braked=True),
        ]
        # tail bumper (tail-strike protection), always active
        self.tail_skid = GearLeg("tail", np.array([x_cg - 7.2, 0.0, 0.45 + mp.cg[2]]), 3 * km, cm)
        self.vi = 10.0
        self.last = {}

    # ---------------------------------------------------------------- helpers
    def initial_state(self, pos, V, euler, throttle=0.0, on_ground=False):
        x = np.zeros(NX)
        x[IDX["pos"]] = pos
        R = quat_to_dcm(euler_to_quat(*euler))
        x[IDX["vel"]] = R.T @ np.asarray(V, float) if not on_ground else 0.0
        x[IDX["quat"]] = euler_to_quat(*euler)
        x[IDX["pwr"]] = throttle
        return x

    def mass(self, x):
        return self.m0 - x[IDX["fuel"]]

    def _gear_force(self, leg: GearLeg, pos, R, V, w, u: Controls, out_F, out_M):
        pc = pos + R @ leg.r_b
        depth = pc[2]                                  # ground at pd = 0
        if depth <= 0.0:
            return 0.0
        vc_b = V + np.cross(w, leg.r_b)
        vc = R @ vc_b
        # progressive (oleo-like) spring: equal to k*depth at the static
        # deflection, three times stiffer at twice the static deflection
        N = leg.k * depth * 0.5 * (1.0 + (depth / self.defl) ** 2) + leg.c * vc[2]
        if N <= 0.0:
            return 0.0
        hx = R[:, 0].copy(); hx[2] = 0.0
        nh = math.hypot(hx[0], hx[1]) or 1.0
        hx /= nh
        if leg.steerable:
            cs, ss = math.cos(u.steer), math.sin(u.steer)
            hx = np.array([cs * hx[0] - ss * hx[1], ss * hx[0] + cs * hx[1], 0.0])
        ht = np.array([-hx[1], hx[0], 0.0])
        vl, vt = vc @ hx, vc @ ht
        mu = self.mu_roll + (self.mu_brake * u.brake if leg.braked else 0.0)
        if leg.name == "tail":
            mu = 0.4
        F = -mu * N * math.tanh(vl / 0.3) * hx - self.mu_side * N * math.tanh(vt / 0.15) * ht \
            - np.array([0.0, 0.0, N])
        Fb = R.T @ F
        out_F += Fb
        out_M += np.cross(leg.r_b, Fb)
        return N

    # ------------------------------------------------------------- derivative
    def derivative(self, x, u: Controls, wind_ned, gust_b, record=False):
        pos, V, q, w = x[0:3], x[3:6], x[6:10], x[10:13]
        de, da, dr, pwr, alpha_f = x[13], x[14], x[15], x[16], x[17]
        m = self.mass(x)
        R = quat_to_dcm(q)
        h = -pos[2]
        _, _, rho, _ = isa(h)
        Vr = V - R.T @ wind_ned - gust_b
        Va = math.sqrt(Vr @ Vr)
        alpha = math.atan2(Vr[2], Vr[0]) if Va > 0.5 else 0.0
        beta = math.asin(max(-1.0, min(1.0, Vr[1] / Va))) if Va > 0.5 else 0.0
        alpha_dot = (alpha - alpha_f) / self.tau_alpha
        qbar = 0.5 * rho * Va * Va
        c = self.aero.coefficients(alpha, beta, w[0], w[1], w[2], Va, alpha_dot,
                                   de, da, dr, u.flap_deg, u.gear_down)
        Fa, Ma = self.aero.forces_moments(c, qbar)
        # propulsion
        P = max(pwr, prop.IDLE) * prop.power_available(rho)
        T, self.vi = prop.thrust(P, max(Vr[0], 0.0), rho, self.vi)
        F = Fa + np.array([T, 0.0, 0.0]) + m * (R.T @ np.array([0.0, 0.0, G0]))
        M = Ma + np.array([0.0, self.z_thrust * T, 0.0])
        # landing gear
        N_tot = 0.0
        if u.gear_down:
            for leg in self.gear:
                N_tot += self._gear_force(leg, pos, R, V, w, u, F, M)
        N_tot += self._gear_force(self.tail_skid, pos, R, V, w, u, F, M)

        dx = np.empty(NX)
        dx[0:3] = R @ V
        dx[3:6] = F / m - np.cross(w, V)
        q0, q1, q2, q3 = q
        p_, q_, r_ = w
        lam = 1.0 - (q @ q)
        dx[6] = 0.5 * (-q1*p_ - q2*q_ - q3*r_) + lam * q0
        dx[7] = 0.5 * (q0*p_ + q2*r_ - q3*q_) + lam * q1
        dx[8] = 0.5 * (q0*q_ - q1*r_ + q3*p_) + lam * q2
        dx[9] = 0.5 * (q0*r_ + q1*q_ - q2*p_) + lam * q3
        dx[10:13] = self.Jinv @ (M - np.cross(w, self.J @ w))
        L = self.lim
        for i, cmd, lim in ((13, u.de, L.de), (14, u.da, L.da), (15, u.dr, L.dr)):
            cmd = min(max(cmd, lim[0]), lim[1])
            dx[i] = min(max((cmd - x[i]) / L.tau, -L.rate), L.rate)
        dx[16] = (min(max(u.throttle, 0.0), 1.0) - pwr) / L.tau_engine
        dx[17] = alpha_dot
        dx[18] = prop.fuel_flow(P)
        if record:
            self.last = dict(Va=Va, alpha=alpha, beta=beta, qbar=qbar, CL=c.CL, CD=c.CD,
                             Cm=c.Cm, thrust=T, power=P, rho=rho, N_gear=N_tot,
                             stall_blend=c.sigma, Fa=Fa, mass=m)
        return dx

    def step(self, x, u: Controls, wind_ned, gust_b, dt):
        """Classical fourth-order Runge-Kutta step."""
        f = self.derivative
        k1 = f(x, u, wind_ned, gust_b)
        k2 = f(x + 0.5 * dt * k1, u, wind_ned, gust_b)
        k3 = f(x + 0.5 * dt * k2, u, wind_ned, gust_b)
        k4 = f(x + dt * k3, u, wind_ned, gust_b)
        xn = x + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        xn[6:10] /= np.linalg.norm(xn[6:10])
        self.derivative(xn, u, wind_ned, gust_b, record=True)
        return xn
