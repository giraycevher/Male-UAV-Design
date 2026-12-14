"""Builds the aerodynamic derivative database of the aircraft.

Sources, in order of priority
-----------------------------
1. Values published in the report from Flow5 (viscous, XFoil-coupled):
   CL at alpha = 0 (0.5610), Cm at alpha = 0 about 0.25 MAC (-0.0050),
   aircraft lift-curve slope 6.2207 /rad, and the drag polar
   (CD0 = 0.01605, e = 0.90, (L/D)max = 31.42).
2. The vortex-lattice model of ``vlm.py`` for every derivative the report
   does not give (pitch damping, all lateral-directional and control
   derivatives, downwash at the tail, upwash ahead of the wing).
3. Semi-empirical fuselage increments (Multhopp strip method, Raymer and
   USAF DATCOM relations), because the lifting-surface model has no body.

Run ``python -m male_uav.aero_database`` to regenerate
``results/aero_derivatives.json``.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from .aircraft import (Aircraft, WING, HTAIL, VTAIL, FUS_LENGTH, FUS_STATIONS,
                       S_REF, B_REF, C_REF)
from .vlm import VLM

RESULTS = Path(__file__).resolve().parents[1] / "results"

# Report values (Final_report.pdf)
FLOW5_CL0 = 0.5610          # eq. (59): alpha = 0, iW = +2.06, iHT = -2.77
FLOW5_CM0_25 = -0.0050      # eq. (59): about 0.25 MAC
FLOW5_CLA = 6.2207          # eq. (72): per rad, -4..4 deg fit
CD0 = 0.01605               # OpenVSP, cruise (Table 17)
K_IND = 0.01768             # 1/(pi e AR), e = 0.90 (eq. 53)
CL_DRAGMIN = 0.05           # shifted-parabola centre (Section 10.7)
CLMAX_CLEAN = 1.4254
CLMAX_TO = 1.9168
CLMAX_LAND = 2.1274
VISCOUS_CTRL = 0.85         # viscous correction on inviscid flap effectiveness


class _Coeffs:
    """Helper: VLM solution -> stability-axis coefficients (U = 1 m/s)."""

    def __init__(self, vlm: VLM, cg: np.ndarray):
        self.vlm, self.cg = vlm, cg

    def __call__(self, alpha=0.0, beta=0.0, phat=0.0, qhat=0.0, rhat=0.0,
                 defl=None, surfaces=None):
        U = 1.0
        V = U * np.array([np.cos(alpha) * np.cos(beta), np.sin(beta),
                          np.sin(alpha) * np.cos(beta)])
        om = np.array([phat * 2 * U / B_REF, qhat * 2 * U / C_REF, rhat * 2 * U / B_REF])
        F, M, G = self.vlm.solve(V, om, self.cg, defl, surfaces)
        qS = 0.5 * U ** 2 * S_REF
        ca, sa = np.cos(alpha), np.sin(alpha)
        CL = -(F[2] * ca - F[0] * sa) / qS
        CD = -(F[0] * ca + F[2] * sa) / qS
        # lateral moments in stability axes (rotate body x,z by alpha)
        Cl_b, Cn_b = M[0] / (qS * B_REF), M[2] / (qS * B_REF)
        Cl = Cl_b * ca + Cn_b * sa
        Cn = -Cl_b * sa + Cn_b * ca
        return dict(CL=CL, CD=CD, CY=F[1] / qS, Cl=Cl, Cm=M[1] / (qS * C_REF), Cn=Cn, G=G)


def _d(f, key, var, h):
    return (f(**{var: h})[key] - f(**{var: -h})[key]) / (2 * h)


def _dd(f, key, name, h):
    return (f(defl={name: h})[key] - f(defl={name: -h})[key]) / (2 * h)


def fuselage_geometry(n=200):
    x = np.linspace(0, FUS_LENGTH, n)
    xs = FUS_STATIONS[:, 0] * FUS_LENGTH
    w = np.interp(x, xs, FUS_STATIONS[:, 1])
    h = np.interp(x, xs, FUS_STATIONS[:, 2])
    return x, w, h


def build(verbose=True) -> dict:
    ac = Aircraft()
    cg = ac.cg.copy()
    vlm = VLM()
    f = _Coeffs(vlm, cg)
    d = {}
    base = f()
    rad = np.radians

    # ---------------- VLM derivatives (per rad) ----------------------------
    ha, hb, hr, hd = rad(0.5), rad(0.5), 0.01, rad(1.0)
    vlm_long = dict(
        CL0=base["CL"], Cm0=base["Cm"],
        CLa=_d(f, "CL", "alpha", ha), Cma=_d(f, "Cm", "alpha", ha),
        CLq=_d(f, "CL", "qhat", hr), Cmq=_d(f, "Cm", "qhat", hr),
        CLde=_dd(f, "CL", "elevator", hd), Cmde=_dd(f, "Cm", "elevator", hd),
        CLdf=_dd(f, "CL", "flap", hd), Cmdf=_dd(f, "Cm", "flap", hd),
    )
    vlm_lat = dict(
        CYb=_d(f, "CY", "beta", hb), Clb=_d(f, "Cl", "beta", hb), Cnb=_d(f, "Cn", "beta", hb),
        CYp=_d(f, "CY", "phat", hr), Clp=_d(f, "Cl", "phat", hr), Cnp=_d(f, "Cn", "phat", hr),
        CYr=_d(f, "CY", "rhat", hr), Clr=_d(f, "Cl", "rhat", hr), Cnr=_d(f, "Cn", "rhat", hr),
        CYda=_dd(f, "CY", "aileron", hd), Clda=_dd(f, "Cl", "aileron", hd), Cnda=_dd(f, "Cn", "aileron", hd),
        CYdr=_dd(f, "CY", "rudder", hd), Cldr=_dd(f, "Cl", "rudder", hd), Cndr=_dd(f, "Cn", "rudder", hd),
    )

    # Wing-alone lift slope and downwash gradient at the horizontal tail.
    fw = lambda **k: f(surfaces=[0], **k)
    CLa_wing = _d(fw, "CL", "alpha", ha)
    P_ht = np.array([[HTAIL.x_quarter_mac, 0.0, HTAIL.z_root]])
    Gp, Gm = f(alpha=ha, surfaces=[0])["G"], f(alpha=-ha, surfaces=[0])["G"]
    w_p = vlm.induced_at(P_ht, Gp, surfaces=[0])[0, 2]
    w_m = vlm.induced_at(P_ht, Gm, surfaces=[0])[0, 2]
    deda = -(w_p - w_m) / (2 * ha)          # downwash = -w_up per unit alpha
    # Horizontal-tail lift slope (isolated, referenced to its own area)
    fh = lambda **k: f(surfaces=[1], **k)
    CLa_ht = _d(fh, "CL", "alpha", ha) * S_REF / HTAIL.area

    # ---------------- Fuselage: Multhopp strip method -----------------------
    x, w, h = fuselage_geometry()
    dx = x[1] - x[0]
    x_le, x_te = WING.x_le_root, WING.x_le_root + WING.c_root
    Pf = np.stack([x, np.zeros_like(x), np.zeros_like(x)], 1)
    up_p = vlm.induced_at(Pf, Gp, surfaces=[0])[:, 2]
    up_m = vlm.induced_at(Pf, Gm, surfaces=[0])[:, 2]
    local = 1.0 + (up_p - up_m) / (2 * ha)          # d(local flow angle)/d(alpha)
    local = np.where((x > x_le) & (x < x_te), 0.0, local)   # wing carry-through
    # dCm/dalpha = (pi/2) / (S c) * sum(w^2 * d eps_u/d alpha * dx)   [per rad]
    Cma_fus = np.pi / 2 / (S_REF * C_REF) * np.sum(w ** 2 * local * dx)
    vol = np.sum(np.pi / 4 * w * h * dx)
    D_over_W = FUS_STATIONS[:, 2].max() / FUS_STATIONS[:, 1].max()
    Cnb_fus = -1.3 * vol / (S_REF * B_REF) * D_over_W            # Raymer eq. 16.48
    x0 = 0.60 * FUS_LENGTH
    S0 = np.pi / 4 * np.interp(x0, x, w) * np.interp(x0, x, h)
    Ki_high_wing = 1.5
    CYb_fus = -2 * Ki_high_wing * S0 / S_REF                     # DATCOM 5.2.1.1
    z_w = -(WING.z_root - 0.0)                                   # wing below axis (+)
    D_f = np.sqrt(FUS_STATIONS[:, 1].max() * FUS_STATIONS[:, 2].max())
    AR = B_REF ** 2 / S_REF
    Clb_wb = 1.2 * np.sqrt(AR) * (z_w / B_REF) * (2 * D_f / B_REF)  # DATCOM 5.2.2.1 (per rad)

    # ---------------- Final model ------------------------------------------
    cg_mac = ac.cg_mac
    CLa = FLOW5_CLA
    hn_vlm = cg_mac - vlm_long["Cma"] / vlm_long["CLa"]
    Cma = vlm_long["Cma"] * CLa / vlm_long["CLa"] + Cma_fus     # VLM hn, Flow5 slope
    hn = cg_mac - Cma / CLa
    Cm0 = FLOW5_CM0_25 + FLOW5_CL0 * (cg_mac - 0.25)            # transfer to the CG
    # alpha-dot terms from the downwash lag (Etkin & Reid, Sec. 5.6)
    VH = HTAIL.area * (HTAIL.x_quarter_mac - WING.x_quarter_mac) / (S_REF * C_REF)
    lt = HTAIL.x_quarter_mac - cg[0]
    eta_t = 0.95
    CLad = 2 * CLa_ht * eta_t * VH * deda
    Cmad = -2 * CLa_ht * eta_t * VH * (lt / C_REF) * deda

    k = VISCOUS_CTRL
    model = dict(
        CL0=FLOW5_CL0, CLa=CLa, CLq=vlm_long["CLq"], CLad=CLad,
        CLde=k * vlm_long["CLde"], CLdf=k * vlm_long["CLdf"],
        Cm0=Cm0, Cma=Cma, Cmq=vlm_long["Cmq"], Cmad=Cmad,
        Cmde=k * vlm_long["Cmde"],
        Cm_per_CLflap=vlm_long["Cmdf"] / vlm_long["CLdf"],
        CD0=CD0, K=K_IND, CL_dragmin=CL_DRAGMIN,
        CYb=vlm_lat["CYb"] + CYb_fus, Clb=vlm_lat["Clb"] + Clb_wb, Cnb=vlm_lat["Cnb"] + Cnb_fus,
        CYp=vlm_lat["CYp"], Clp=vlm_lat["Clp"], Cnp=vlm_lat["Cnp"],
        CYr=vlm_lat["CYr"], Clr=vlm_lat["Clr"], Cnr=vlm_lat["Cnr"],
        CYda=k * vlm_lat["CYda"], Clda=k * vlm_lat["Clda"], Cnda=k * vlm_lat["Cnda"],
        CYdr=k * vlm_lat["CYdr"], Cldr=k * vlm_lat["Cldr"], Cndr=k * vlm_lat["Cndr"],
        CLmax_clean=CLMAX_CLEAN, CLmax_to=CLMAX_TO, CLmax_land=CLMAX_LAND,
    )
    out = dict(
        reference=dict(S=S_REF, b=B_REF, c=C_REF, cg_report_frame=cg.tolist(), cg_mac=cg_mac,
                       alpha_ref_deg=0.0),
        model=model,
        vlm=dict(**vlm_long, **vlm_lat, hn=hn_vlm, CLa_wing=CLa_wing, CLa_ht_own_area=CLa_ht,
                 deda=deda, n_panels=int(len(vlm.lat.A))),
        fuselage=dict(Cma_fus=Cma_fus, Cnb_fus=Cnb_fus, CYb_fus=CYb_fus, Clb_wing_body=Clb_wb,
                      volume=vol, S0=S0),
        derived=dict(hn=hn, static_margin=hn - cg_mac, VH=VH, lt=lt, eta_t=eta_t,
                     helmbold_wing=2 * np.pi * AR / (2 + np.sqrt(AR ** 2 + 4))),
        report=dict(CL0=FLOW5_CL0, Cm0_25=FLOW5_CM0_25, CLa=FLOW5_CLA, hn=0.564, deda=0.182,
                    aw_per_rad=0.0997 * 180 / np.pi, at_per_rad=0.0760 * 180 / np.pi),
    )
    if verbose:
        print(json.dumps(out, indent=1, default=float))
    return out


if __name__ == "__main__":
    RESULTS.mkdir(exist_ok=True)
    data = build()
    (RESULTS / "aero_derivatives.json").write_text(json.dumps(data, indent=2, default=float))
