"""Path following (Beard & McLain, Ch. 10) and waypoint management (Ch. 11).

Straight line through r with unit direction q:
    chi_q   = atan2(q_e, q_n)
    e_py    = -sin(chi_q) (p_n - r_n) + cos(chi_q) (p_e - r_e)     (cross-track error)
    chi_c   = chi_q - chi_inf * (2/pi) * atan(k_path * e_py)
Orbit of centre c, radius rho and direction lam (+1 clockwise):
    d       = |p - c|,   varphi = atan2(p_e - c_e, p_n - c_n)
    chi_c   = varphi + lam * (pi/2 + atan(k_orbit * (d - rho) / rho))
Both laws make the cross-track error converge asymptotically for a vehicle
that tracks the commanded course (Beard & McLain, Theorems 10.1 and 10.2).
"""
from __future__ import annotations

import math
import numpy as np


def wrap_to(chi_c, chi):
    """Unwrap chi_c so that |chi_c - chi| <= pi."""
    while chi_c - chi > math.pi:
        chi_c -= 2 * math.pi
    while chi_c - chi < -math.pi:
        chi_c += 2 * math.pi
    return chi_c


def follow_line(pos, r, q, chi, chi_inf=math.radians(60), k_path=0.004):
    chi_q = wrap_to(math.atan2(q[1], q[0]), chi)
    e_py = -math.sin(chi_q) * (pos[0] - r[0]) + math.cos(chi_q) * (pos[1] - r[1])
    return chi_q - chi_inf * 2 / math.pi * math.atan(k_path * e_py), e_py


def follow_orbit(pos, c, rho, lam, chi, k_orbit=4.0):
    d = math.hypot(pos[0] - c[0], pos[1] - c[1])
    varphi = wrap_to(math.atan2(pos[1] - c[1], pos[0] - c[0]), chi)
    return varphi + lam * (math.pi / 2 + math.atan(k_orbit * (d - rho) / rho)), d - rho


class WaypointPath:
    """Straight-line waypoint following with half-plane switching."""

    def __init__(self, wps):
        self.w = [np.asarray(p, float) for p in wps]
        self.i = 1

    @property
    def done(self):
        return self.i >= len(self.w)

    def command(self, pos, chi):
        i = min(self.i, len(self.w) - 1)
        a, b = self.w[i - 1], self.w[i]
        q = (b - a) / np.linalg.norm(b - a)
        if i + 1 < len(self.w):
            q2 = (self.w[i + 1] - b) / np.linalg.norm(self.w[i + 1] - b)
            n = (q + q2) / (np.linalg.norm(q + q2) or 1.0)
        else:
            n = q
        if (pos[:2] - b) @ n >= 0.0:          # crossed the half plane at b
            self.i += 1
        return follow_line(pos, a, q, chi)
