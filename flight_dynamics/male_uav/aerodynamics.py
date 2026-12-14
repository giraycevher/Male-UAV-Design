"""Nonlinear aerodynamic coefficient model built on the derivative database.

Longitudinal (stability axes)
    CL = CL0 + CLa a + CLq qh + CLad adh + CLde de + dCL_flap      (attached flow)
    blended with a flat-plate model past the stall:  CL = (1-s) CL_lin + s CL_fp
    CD = CDmin + K (CL - CL_dm)^2 + dCD_flap + dCD_gear            (report polar)
    Cm = Cm0 + Cma a + Cmq qh + Cmad adh + Cmde de + dCm_flap
Lateral-directional (stability axes, then rotated to body axes)
    CY = CYb b + CYp ph + CYr rh + CYda da + CYdr dr   (same form for Cl, Cn)
with qh = q c/(2V), ph = p b/(2V), rh = r b/(2V), adh = alpha_dot c/(2V).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "results" / "aero_derivatives.json"

# Flap schedule (single-slotted, report Section 6.4): the lift increment at
# constant alpha is taken equal to the CLmax increment of each setting.
FLAP_SETTINGS = {0: (0.0, 0.0), 15: (0.4914, 15.0), 40: (0.7020, 40.0)}
GEAR_DCD = 0.010           # extended tricycle gear, D/q ~ 0.28 m^2
F_FLAP = 0.0074            # Raymer eq. 12.61, slotted flap
FLAP_CHORD, FLAP_SPAN_AREA = 0.20, 0.595


@dataclass
class AeroCoeffs:
    CL: float
    CD: float
    CY: float
    Cl: float
    Cm: float
    Cn: float
    alpha: float
    beta: float
    sigma: float


class Aerodynamics:
    def __init__(self, path: Path = DATA):
        d = json.loads(Path(path).read_text())
        self.m = d["model"]
        self.ref = d["reference"]
        self.S, self.b, self.c = self.ref["S"], self.ref["b"], self.ref["c"]
        self.CDmin = self.m["CD0"] - self.m["K"] * self.m["CL_dragmin"] ** 2
        self.M_blend = 30.0
        self._alpha0 = {}
        for flap, (dcl, _) in FLAP_SETTINGS.items():
            clmax = {0: self.m["CLmax_clean"], 15: self.m["CLmax_to"], 40: self.m["CLmax_land"]}[flap]
            self._alpha0[flap] = self._fit_stall(dcl, clmax)

    # -------------------------------------------------------------------
    def _cl_static(self, a, dcl, a0):
        m = self.m
        lin = m["CL0"] + dcl + m["CLa"] * a
        s = self._sigma(a, a0)
        fp = 2.0 * math.copysign(1.0, a) * math.sin(a) ** 2 * math.cos(a)
        return (1 - s) * lin + s * fp

    def _sigma(self, a, a0):
        M = self.M_blend
        e1 = math.exp(min(-M * (a - a0), 60.0))
        e2 = math.exp(min(M * (a + a0), 60.0))
        return (1 + e1 + e2) / ((1 + e1) * (1 + e2))

    def _fit_stall(self, dcl, clmax):
        """Blend angle a0 such that the peak of CL(alpha) equals CLmax."""
        lo, hi = math.radians(5), math.radians(25)
        al = np.radians(np.linspace(0, 30, 601))
        for _ in range(50):
            a0 = 0.5 * (lo + hi)
            peak = max(self._cl_static(a, dcl, a0) for a in al)
            lo, hi = (a0, hi) if peak < clmax else (lo, a0)
        return 0.5 * (lo + hi)

    def stall_alpha(self, flap=0):
        a0 = self._alpha0[flap]
        al = np.radians(np.linspace(0, 30, 3001))
        cl = [self._cl_static(a, FLAP_SETTINGS[flap][0], a0) for a in al]
        return float(al[int(np.argmax(cl))])

    def flap_increments(self, flap_deg: float):
        """Interpolate dCL, dCD and dCm for an intermediate flap angle."""
        if flap_deg <= 0:
            return 0.0, 0.0, 0.0
        if flap_deg <= 15:
            dcl = FLAP_SETTINGS[15][0] * flap_deg / 15.0
        else:
            k = (flap_deg - 15.0) / 25.0
            dcl = FLAP_SETTINGS[15][0] + k * (FLAP_SETTINGS[40][0] - FLAP_SETTINGS[15][0])
        dcd = F_FLAP * FLAP_CHORD * FLAP_SPAN_AREA * max(flap_deg - 10.0, 0.0) + 0.0008 * flap_deg / 15
        dcm = self.m["Cm_per_CLflap"] * dcl
        return dcl, dcd, dcm

    def _alpha0_for(self, flap_deg):
        if flap_deg <= 15:
            k = flap_deg / 15.0
            return self._alpha0[0] + k * (self._alpha0[15] - self._alpha0[0])
        k = (flap_deg - 15.0) / 25.0
        return self._alpha0[15] + k * (self._alpha0[40] - self._alpha0[15])

    # -------------------------------------------------------------------
    def coefficients(self, alpha, beta, p, q, r, Va, alpha_dot, de, da, dr,
                     flap_deg=0.0, gear_down=False) -> AeroCoeffs:
        m = self.m
        V = max(Va, 1.0)
        ph, qh, rh = p * self.b / (2 * V), q * self.c / (2 * V), r * self.b / (2 * V)
        adh = alpha_dot * self.c / (2 * V)
        dcl_f, dcd_f, dcm_f = self.flap_increments(flap_deg)
        a0 = self._alpha0_for(flap_deg)
        s = self._sigma(alpha, a0)
        cl_lin = m["CL0"] + dcl_f + m["CLa"] * alpha
        cl_fp = 2.0 * math.copysign(1.0, alpha) * math.sin(alpha) ** 2 * math.cos(alpha)
        CL = (1 - s) * cl_lin + s * cl_fp \
            + m["CLq"] * qh + m["CLad"] * adh + m["CLde"] * de
        cl_att = min(max(cl_lin, -1.3), 2.3)
        cd_att = self.CDmin + m["K"] * (cl_att - m["CL_dragmin"]) ** 2
        cd_fp = 0.05 + 1.9 * math.sin(alpha) ** 2
        CD = (1 - s) * cd_att + s * cd_fp + dcd_f + (GEAR_DCD if gear_down else 0.0) \
            + 0.30 * beta ** 2 + 0.002 * abs(de) + 0.002 * (abs(da) + abs(dr))
        Cm = m["Cm0"] + m["Cma"] * alpha + m["Cmq"] * qh + m["Cmad"] * adh \
            + m["Cmde"] * de + dcm_f - s * 0.25 * math.sin(alpha)
        CY = m["CYb"] * beta + m["CYp"] * ph + m["CYr"] * rh + m["CYda"] * da + m["CYdr"] * dr
        Cl = m["Clb"] * beta + m["Clp"] * ph + m["Clr"] * rh + m["Clda"] * da + m["Cldr"] * dr
        Cn = m["Cnb"] * beta + m["Cnp"] * ph + m["Cnr"] * rh + m["Cnda"] * da + m["Cndr"] * dr
        return AeroCoeffs(CL, CD, CY, Cl, Cm, Cn, alpha, beta, s)

    def forces_moments(self, c: AeroCoeffs, qbar: float):
        """Aerodynamic force and moment in body axes (FRD)."""
        ca, sa = math.cos(c.alpha), math.sin(c.alpha)
        qS = qbar * self.S
        X = qS * (-c.CD * ca + c.CL * sa)
        Z = qS * (-c.CD * sa - c.CL * ca)
        Y = qS * c.CY
        # stability-axis rolling/yawing moments -> body axes
        Lb = qS * self.b * (c.Cl * ca - c.Cn * sa)
        Nb = qS * self.b * (c.Cl * sa + c.Cn * ca)
        Mb = qS * self.c * c.Cm
        return np.array([X, Y, Z]), np.array([Lb, Mb, Nb])
