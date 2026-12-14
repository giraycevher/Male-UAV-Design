"""Horseshoe vortex-lattice method (VLM) for wing + horizontal tail + fin.

The method follows Katz & Plotkin, *Low-Speed Aerodynamics*, Ch. 12, and the
conventions of AVL (Drela & Youngren):

* every panel carries a horseshoe vortex; its bound leg lies on the panel
  quarter-chord line and its trailing legs run to x = +infinity (aft);
* the flow-tangency condition  (V_air + v_induced) . n = 0  is enforced at
  the three-quarter-chord control point of every panel;
* camber, incidence and control-surface deflections only tilt the panel
  normal (planar, small-angle geometry, as in AVL);
* forces follow from Kutta-Joukowski on each bound leg,
  F = rho * Gamma * (V_local x l), with V_local including the velocity
  induced by all other vortices, so induced drag, side force and the
  rotary derivatives are captured.

All geometry is in the report frame (x aft, y right, z up).  The fuselage
and propeller are not modelled, exactly as in the Flow5 analysis of the
report; their contributions are added separately in ``aero_database.py``.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .aircraft import (WING, HTAIL, VTAIL, AILERON, ELEVATOR, RUDDER, FLAP,
                       Surface, ControlSurface)

FAR = 2.0e4   # length of the "semi-infinite" trailing legs [m]


def naca4_camber_slope(xc: np.ndarray, m: float, p: float) -> np.ndarray:
    """dz_c/dx of a NACA 4-digit mean line at chord fraction xc."""
    if m == 0.0:
        return np.zeros_like(xc)
    return np.where(xc < p, 2 * m / p ** 2 * (p - xc),
                    2 * m / (1 - p) ** 2 * (p - xc))


def _rot(axis: np.ndarray, ang: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Rodrigues rotation of vectors v (N,3) about unit axes (N,3) by ang (N,)."""
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    return v * c + np.cross(axis, v) * s + axis * np.sum(axis * v, 1)[:, None] * (1 - c)


@dataclass
class Lattice:
    A: np.ndarray        # bound-leg start points (N,3)
    B: np.ndarray        # bound-leg end points (N,3)
    cp: np.ndarray       # control points (N,3)
    n0: np.ndarray       # undeflected normal before camber/incidence (N,3)
    axis: np.ndarray     # hinge/rotation axis per panel (N,3)
    theta0: np.ndarray   # incidence + camber local angle [rad] (N,)
    surf: np.ndarray     # surface index per panel
    side: np.ndarray     # +1 right/upper, -1 left
    ctrl: dict           # name -> (mask, sign per panel)
    area: np.ndarray


def _surface_panels(s: Surface, chord_breaks, n_span: int, cosine: bool):
    """Panels for one surface (both halves when symmetric)."""
    t = np.linspace(0, 1, n_span + 1)
    eta = 0.5 * (1 - np.cos(np.pi * t)) if not cosine else np.sin(0.5 * np.pi * t)
    tan_le = np.tan(np.radians(s.sweep_le_deg))
    xb = np.asarray(chord_breaks)
    out = []
    sides = (1, -1) if s.symmetric else (1,)
    for side in sides:
        for j in range(n_span):
            e0, e1 = eta[j], eta[j + 1]
            for i in range(len(xb) - 1):
                f0, f1 = xb[i], xb[i + 1]
                pts = []
                for e in (e0, e1):
                    sp = e * s.semi_span
                    c = s.chord(e)
                    xle = s.x_le_root + sp * tan_le
                    if s.vertical:
                        base = lambda f, xle=xle, c=c, sp=sp: np.array([xle + f * c, 0.0, s.z_root + sp])
                    else:
                        base = lambda f, xle=xle, c=c, sp=sp: np.array([xle + f * c, side * sp, s.z_root])
                    pts.append((base(f0 + 0.25 * (f1 - f0)), base(f0 + 0.75 * (f1 - f0)),
                                base(f0), base(f1)))
                (q0, c0, l0, t0), (q1, c1, l1, t1) = pts
                # Bound leg must run left -> right (or bottom -> top) for +Gamma
                if s.vertical or side == 1:
                    A, B = q0, q1
                else:
                    A, B = q1, q0
                cp = 0.5 * (c0 + c1)
                emid = 0.5 * (e0 + e1)
                xc_cp = f0 + 0.75 * (f1 - f0)
                area = 0.5 * (np.linalg.norm(t0 - l0) + np.linalg.norm(t1 - l1)) * \
                    np.linalg.norm((q1 - q0) - np.dot(q1 - q0, [1, 0, 0]) * np.array([1, 0, 0]))
                out.append(dict(A=A, B=B, cp=cp, side=side, eta=emid, xc=xc_cp,
                                x_mid=0.5 * (f0 + f1), area=area))
    return out


def build_lattice(n_wing=28, n_ht=10, n_vt=10) -> Lattice:
    # Chordwise break points include the hinge lines of the control surfaces.
    defs = [
        (WING, [0.0, 0.15, 0.35, 0.55, 0.80, 1.0], n_wing, True),
        (HTAIL, [0.0, 0.20, 0.42, 0.65, 0.82, 1.0], n_ht, True),
        (VTAIL, [0.0, 0.20, 0.45, 0.70, 0.85, 1.0], n_vt, False),
    ]
    ctrl_defs = {"aileron": AILERON, "elevator": ELEVATOR, "rudder": RUDDER, "flap": FLAP}
    A, B, cp, n0, ax, th, sid, side, area = ([] for _ in range(9))
    ctrl = {k: ([], []) for k in ctrl_defs}
    for k, (s, br, n, cos_sp) in enumerate(defs):
        for p in _surface_panels(s, br, n, cos_sp):
            A.append(p["A"]); B.append(p["B"]); cp.append(p["cp"]); area.append(p["area"])
            span_dir = (p["B"] - p["A"]) / np.linalg.norm(p["B"] - p["A"])
            if s.vertical:
                n0.append(np.array([0.0, 1.0, 0.0]))
                # rotation about +z by theta gives n = (-sin, cos, 0); a positive
                # local "incidence" of the fin is defined as nose-left (TE right)
                ax.append(np.array([0.0, 0.0, 1.0]))
            else:
                n0.append(np.array([0.0, 0.0, 1.0]))
                ax.append(np.array([0.0, span_dir[1] * np.sign(span_dir[1]), span_dir[2]]) /
                          np.linalg.norm([0.0, span_dir[1], span_dir[2]]))
            slope = naca4_camber_slope(np.array([p["xc"]]), s.camber, s.camber_pos)[0]
            th.append(np.radians(s.incidence_deg) - np.arctan(slope))
            sid.append(k); side.append(p["side"])
            for name, cs in ctrl_defs.items():
                surf_ok = cs.surface == s.name
                inside = surf_ok and (cs.eta_in <= p["eta"] <= cs.eta_out) and \
                    (p["x_mid"] >= 1.0 - cs.chord_ratio - 1e-9)
                if name == "aileron":
                    sign = -float(p["side"])     # +da: right TE up, left TE down
                elif name == "rudder":
                    sign = -1.0                  # +dr: TE left (n rotates by -dr)
                else:
                    sign = 1.0                   # +de, +df: TE down
                ctrl[name][0].append(inside)
                ctrl[name][1].append(sign)
    ctrl = {k: (np.array(v[0]), np.array(v[1])) for k, v in ctrl.items()}
    return Lattice(np.array(A), np.array(B), np.array(cp), np.array(n0), np.array(ax),
                   np.array(th), np.array(sid), np.array(side), ctrl, np.array(area))


def _segment(P, P1, P2):
    """Velocity at points P (M,3) induced by unit-strength segments P1->P2 (N,3).

    Returns (M,N,3)."""
    r1 = P[:, None, :] - P1[None, :, :]
    r2 = P[:, None, :] - P2[None, :, :]
    r0 = (P2 - P1)[None, :, :]
    cr = np.cross(r1, r2)
    cr2 = np.sum(cr * cr, -1)
    n1 = np.linalg.norm(r1, axis=-1)
    n2 = np.linalg.norm(r2, axis=-1)
    core = 1e-10 + 1e-6 * np.sum(r0 * r0, -1)
    k = np.where(cr2 > core,
                 np.sum(r0 * (r1 / n1[..., None] - r2 / n2[..., None]), -1) / (4 * np.pi * np.maximum(cr2, core)),
                 0.0)
    return cr * k[..., None]


def horseshoe_velocity(P, lat: Lattice, bound=True):
    """Induced velocity (M,N,3) at P from unit horseshoes of the lattice."""
    Ainf = lat.A + np.array([FAR, 0, 0])
    Binf = lat.B + np.array([FAR, 0, 0])
    v = _segment(P, Ainf, lat.A) + _segment(P, lat.B, Binf)
    if bound:
        v = v + _segment(P, lat.A, lat.B)
    return v


class VLM:
    def __init__(self, lattice: Lattice | None = None, rho: float = 1.0):
        self.lat = lattice if lattice is not None else build_lattice()
        self.rho = rho
        self.Vcp = horseshoe_velocity(self.lat.cp, self.lat)          # (N,N,3)
        self.mid = 0.5 * (self.lat.A + self.lat.B)
        self.Vmid = horseshoe_velocity(self.mid, self.lat)             # (N,N,3)
        self.l = self.lat.B - self.lat.A

    def normals(self, defl: dict | None = None) -> np.ndarray:
        th = self.lat.theta0.copy()
        for name, ang in (defl or {}).items():
            mask, sign = self.lat.ctrl[name]
            th = th + np.where(mask, sign * ang, 0.0)
        return _rot(self.lat.axis, th, self.lat.n0)

    def solve(self, V_body: np.ndarray, omega_body: np.ndarray, cg: np.ndarray,
              defl: dict | None = None, surfaces=None):
        """Solve for circulations and return force/moment in BODY axes (FRD).

        V_body, omega_body : aircraft velocity and angular rate (FRD) [m/s, rad/s]
        cg                 : moment reference point, report frame
        surfaces           : optional subset of surface indices kept in the solve
        """
        lat = self.lat
        T = np.array([-1.0, 1.0, -1.0])               # FRD <-> report frame
        n = self.normals(defl)
        keep = np.ones(len(n), bool) if surfaces is None else np.isin(lat.surf, surfaces)

        def v_air(P):
            r_b = (P - cg) * T                         # body-axis arm
            return -(V_body + np.cross(omega_body, r_b)) * T   # report-frame air velocity

        Vcp = v_air(lat.cp)
        AIC = np.einsum("ijk,ik->ij", self.Vcp, n)
        AIC = AIC[np.ix_(keep, keep)]
        rhs = -np.sum(Vcp * n, 1)[keep]
        G = np.zeros(len(n))
        G[keep] = np.linalg.solve(AIC, rhs)
        Vm = v_air(self.mid) + np.einsum("ijk,j->ik", self.Vmid, G)
        F = self.rho * G[:, None] * np.cross(Vm, self.l)       # report frame
        arm = self.mid - cg
        M = np.cross(arm, F)
        F_b = (F * T).sum(0)                                     # body axes
        M_b = (M * T).sum(0)
        return F_b, M_b, G

    def induced_at(self, P: np.ndarray, G: np.ndarray, surfaces=None):
        lat = self.lat
        keep = np.ones(len(G), bool) if surfaces is None else np.isin(lat.surf, surfaces)
        V = horseshoe_velocity(np.atleast_2d(P), lat)
        return np.einsum("ijk,j->ik", V[:, keep, :], G[keep])
