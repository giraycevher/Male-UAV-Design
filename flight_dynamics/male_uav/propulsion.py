"""Continental TSIO-360 + 3-blade tractor propeller (D = 1.90 m).

Engine power (report Section 12.2, Gagg & Farrar lapse):
    P(h) = P_SL * (1.132 sigma - 0.132) * throttle
Propeller thrust from actuator-disk (momentum) theory with a profile
efficiency eta_prof that accounts for blade drag and swirl:
    eta_prof P = T (V + v_i),     T = 2 rho A v_i (V + v_i)
At cruise this gives eta = eta_prof * eta_ideal ~ 0.80, the report value.
Fuel flow uses the report brake-specific fuel consumption.
"""
from __future__ import annotations

import math

from .aircraft import P_RATED_W, PROP_DIAMETER
from .atmosphere import RHO0

ETA_PROF = 0.83
BSFC = 0.45 * 0.45359237 / (745.7 * 3600.0)   # 0.45 lb/(hp h) -> kg/J
DISK_AREA = math.pi * PROP_DIAMETER ** 2 / 4
IDLE = 0.025                                   # flight-idle power fraction (prop near zero thrust)


def power_available(rho: float) -> float:
    sigma = rho / RHO0
    return P_RATED_W * max(1.132 * sigma - 0.132, 0.0)


def thrust(power_shaft: float, V: float, rho: float, vi_guess: float = 10.0):
    """Solve the actuator-disk equations for thrust and induced velocity."""
    Pe = ETA_PROF * max(power_shaft, 0.0)
    if Pe <= 1.0:
        return 0.0, 0.0
    V = max(V, 0.0)
    k = 2 * rho * DISK_AREA
    v = max(vi_guess, 0.5)
    for _ in range(8):            # Newton on f(v) = k v (V+v)^2 - Pe
        f = k * v * (V + v) ** 2 - Pe
        df = k * ((V + v) ** 2 + 2 * v * (V + v))
        v = max(v - f / df, 1e-3)
    return k * v * (V + v), v


def fuel_flow(power_shaft: float) -> float:
    return BSFC * max(power_shaft, 0.0)
