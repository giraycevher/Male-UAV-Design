"""International Standard Atmosphere (troposphere, h < 11 km) and wind models."""
from __future__ import annotations

import math
import numpy as np

T0, P0, RHO0, R_AIR, LAPSE, GAMMA = 288.15, 101325.0, 1.225, 287.053, 0.0065, 1.4
G0 = 9.80665
FT = 0.3048
KT = 0.514444


def isa(h: float):
    """Return (T [K], p [Pa], rho [kg/m^3], a [m/s]) at geometric altitude h [m].

    T = T0 - L h,   p = p0 (T/T0)^(g0/(R L)),   rho = p / (R T),   a = sqrt(gamma R T)
    """
    h = min(max(h, -500.0), 11000.0)
    T = T0 - LAPSE * h
    p = P0 * (T / T0) ** (G0 / (R_AIR * LAPSE))
    rho = p / (R_AIR * T)
    return T, p, rho, math.sqrt(GAMMA * R_AIR * T)


def density(h: float) -> float:
    return isa(h)[2]


def eas_to_tas(v_eas: float, h: float) -> float:
    """At M < 0.3 calibrated ~ equivalent airspeed:  V_T = V_E / sqrt(sigma)."""
    return v_eas / math.sqrt(density(h) / RHO0)


def tas_to_eas(v_tas: float, h: float) -> float:
    return v_tas * math.sqrt(density(h) / RHO0)


class Wind:
    """Steady wind aloft (NED) plus Dryden turbulence (body axes).

    The steady wind blows from ``from_deg`` and fades linearly to zero below
    ``h_floor`` so that take-off and landing are flown in calm air.  The
    turbulence follows the MIL-F-8785C Dryden spectra; the filters are
    integrated with an explicit Euler step driven by white noise of unit
    power spectral density (discrete variance 1/dt).
    """

    def __init__(self, speed=6.0, from_deg=270.0, h_floor=300.0, h_full=1500.0,
                 sigma=0.8, seed=4, enabled=True):
        self.speed, self.from_deg = speed, from_deg
        self.h_floor, self.h_full = h_floor, h_full
        self.sigma = sigma
        self.rng = np.random.default_rng(seed)
        self.xu = 0.0
        self.xv = np.zeros(2)
        self.xw = np.zeros(2)
        self.enabled = enabled
        self.gust = np.zeros(3)

    def steady(self, h: float) -> np.ndarray:
        if not self.enabled:
            return np.zeros(3)
        k = np.clip((h - self.h_floor) / (self.h_full - self.h_floor), 0.0, 1.0)
        to = math.radians(self.from_deg + 180.0)       # direction the air moves to
        return k * self.speed * np.array([math.cos(to), math.sin(to), 0.0])

    def step(self, h: float, Va: float, dt: float) -> np.ndarray:
        """Advance the Dryden filters one step; return the body-axis gust."""
        if not self.enabled or Va < 5.0:
            self.gust[:] = 0.0
            return self.gust
        hf = max(h, 3.0) / FT                          # feet
        if hf < 1000.0:   # low-altitude model
            Lw = hf
            Lu = Lv = hf / (0.177 + 0.000823 * hf) ** 1.2
            sw = self.sigma * min(1.0, h / 60.0)
            su = sv = sw / (0.177 + 0.000823 * hf) ** 0.4
            Lu, Lv, Lw = Lu * FT, Lv * FT, Lw * FT
        else:
            Lu = Lv = Lw = 533.0
            su = sv = sw = self.sigma
        n = self.rng.standard_normal(3) / math.sqrt(dt)
        # u: first order  su sqrt(2Lu/(pi V)) / (1 + Lu/V s)
        tu = Lu / Va
        self.xu += dt * (-self.xu + n[0]) / tu
        gu = su * math.sqrt(2 * Lu / (math.pi * Va)) * self.xu
        out = [gu]
        for x, L, s, k in ((self.xv, Lv, sv, 1), (self.xw, Lw, sw, 2)):
            # s sqrt(L/(pi V)) (1 + sqrt3 L/V s) / (1 + L/V s)^2  (controllable form)
            tau = L / Va
            a1, a0 = 2.0 / tau, 1.0 / tau ** 2
            x0, x1 = x
            x[0] = x0 + dt * x1
            x[1] = x1 + dt * (-a0 * x0 - a1 * x1 + n[k])
            gain = s * math.sqrt(L / (math.pi * Va))
            out.append(gain * a0 * (x[0] + math.sqrt(3) * tau * x[1]))
        self.gust = np.array(out)
        return self.gust
