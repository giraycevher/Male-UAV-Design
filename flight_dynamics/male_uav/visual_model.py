"""3D visual model of the aircraft and the airfield for MuJoCo rendering.

The renderer plays back a logged trajectory (kinematic playback), so every
part is a *mocap* body whose world pose is set each frame.  Geometry is built
from the same numbers as the flight model (``aircraft.py``):

* fuselage   - loft of super-elliptic sections through the OpenVSP stations
* surfaces   - NACA 4415 (wing) and NACA 0009 (tails) lofts, with the flaps,
               ailerons, elevator and rudder as separate hinged meshes
* propeller  - three blades plus a translucent disc, tractor at the nose
* gear       - nose and main legs that fold away when the gear is retracted

Frames
------
Model frame "FLU": origin at the CG, x forward, y left, z up.  A report-frame
point (x aft, y right, z up) maps to (x_cg - x, -y, z - z_cg).
World frame "NWU": x north, y west, z up.  With T = diag(1, -1, -1),
R_world = T R_ned T  where R_ned is the body(FRD) -> NED rotation.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .aircraft import (Aircraft, WING, HTAIL, VTAIL, AILERON, FLAP, ELEVATOR, RUDDER,
                       FUS_LENGTH, PROP_DIAMETER, NOSE_GEAR_X, MAIN_GEAR_X,
                       MAIN_GEAR_TRACK, GEAR_AXIS_HEIGHT)

T = np.diag([1.0, -1.0, -1.0])


# ---------------------------------------------------------------- airfoils
def naca4(m, p, t, n=40):
    """Closed NACA 4-digit contour, x from TE over the upper side to TE."""
    beta = np.linspace(0, math.pi, n)
    x = 0.5 * (1 - np.cos(beta))
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    if m > 0:
        yc = np.where(x < p, m / p**2 * (2 * p * x - x**2), m / (1 - p)**2 * (1 - 2 * p + 2 * p * x - x**2))
        dyc = np.where(x < p, 2 * m / p**2 * (p - x), 2 * m / (1 - p)**2 * (p - x))
    else:
        yc = np.zeros_like(x)
        dyc = np.zeros_like(x)
    th = np.arctan(dyc)
    xu, yu = x - yt * np.sin(th), yc + yt * np.cos(th)
    xl, yl = x + yt * np.sin(th), yc - yt * np.cos(th)
    return (xu, yu), (xl, yl)


def section(surf, c0, c1, n=36):
    """Airfoil contour (chordwise fraction c0..c1), as (x/c, thickness-dir) loop."""
    (xu, yu), (xl, yl) = naca4(surf.camber, surf.camber_pos, surf.thickness, 200)
    xs = np.linspace(c0, c1, n)
    up = np.interp(xs, xu, yu)
    lo = np.interp(xs, xl, yl)
    # loop: upper surface c0->c1, lower surface c1->c0
    return np.concatenate([xs, xs[::-1]]), np.concatenate([up, lo[::-1]])


def loft(rings):
    """Triangulate a list of closed rings (each k x 3) with end caps."""
    k = len(rings[0])
    V = np.concatenate(rings)
    F = []
    for i in range(len(rings) - 1):
        a, b = i * k, (i + 1) * k
        for j in range(k):
            j2 = (j + 1) % k
            F.append((a + j, b + j, b + j2))
            F.append((a + j, b + j2, a + j2))
    # caps (fan around the ring centroid)
    V = list(V)
    for idx, flip in ((0, True), (len(rings) - 1, False)):
        c = rings[idx].mean(axis=0)
        ci = len(V)
        V.append(c)
        base = idx * k
        for j in range(k):
            j2 = (j + 1) % k
            F.append((ci, base + j2, base + j) if flip else (ci, base + j, base + j2))
    return np.array(V), np.array(F)


@dataclass
class Part:
    name: str
    verts: np.ndarray          # model frame (FLU), relative to the part origin
    faces: np.ndarray
    rgba: tuple
    origin: np.ndarray         # part origin in the model frame
    hinge: np.ndarray | None = None   # unit hinge axis (model frame)
    signal: str | None = None  # which logged channel drives it
    gain: float = 1.0          # deflection = gain * signal (sign convention)
    kind: str = "mesh"


class AircraftVisual:
    def __init__(self, ac: Aircraft | None = None):
        self.ac = ac or Aircraft()
        self.cg = self.ac.cg
        self.parts: list[Part] = []
        self._build()

    # report frame -> model frame
    def m(self, x, y, z):
        return np.stack([self.cg[0] - np.asarray(x), -np.asarray(y), np.asarray(z) - self.cg[2]], -1)

    def _surface(self, surf, eta0, eta1, c0, c1, side=1, n_span=10, n_chord=26):
        """Mesh of a surface patch in the model frame."""
        xs, ys = section(surf, c0, c1, n_chord)
        inc = math.radians(surf.incidence_deg)
        rings = []
        for eta in np.linspace(eta0, eta1, n_span):
            s = eta * surf.semi_span
            c = float(surf.chord(eta))
            x_le = surf.x_le_root + s * math.tan(math.radians(surf.sweep_le_deg))
            # incidence: rotate the section about its quarter chord (nose up)
            xc, zc = (xs - 0.25) * c, ys * c
            xr = 0.25 * c + xc * math.cos(inc) + zc * math.sin(inc)
            zr = -xc * math.sin(inc) + zc * math.cos(inc)
            if surf.vertical:
                pts = self.m(x_le + xr, zr, surf.z_root + s + 0 * xr)
            else:
                pts = self.m(x_le + xr, side * s + 0 * xr, surf.z_root + zr)
            rings.append(pts)
        if side < 0:
            rings = rings[::-1]
        return loft(rings)

    def _hinge(self, surf, cs, side=1):
        """Hinge line end points (model frame) at the control-surface leading edge."""
        pts = []
        for eta in (cs.eta_in, cs.eta_out):
            s = eta * surf.semi_span
            c = float(surf.chord(eta))
            x = surf.x_le_root + s * math.tan(math.radians(surf.sweep_le_deg)) + (1 - cs.chord_ratio) * c
            if surf.vertical:
                pts.append(self.m(x, 0.0, surf.z_root + s))
            else:
                pts.append(self.m(x, side * s, surf.z_root))
        return pts

    def _add_hinged(self, name, surf, cs, side, signal, rgba, sense):
        V, F = self._surface(surf, cs.eta_in, cs.eta_out, 1 - cs.chord_ratio - 0.01, 1.0, side)
        p0, p1 = self._hinge(surf, cs, side)
        axis = (p1 - p0) / np.linalg.norm(p1 - p0)
        # choose the sign so that a positive signal moves the trailing edge
        # in the direction 'sense' (model frame vector)
        te = V[np.argmin(V[:, 0])] - p0
        test = _rot(axis, 0.1) @ te - te
        g = 1.0 if test @ sense > 0 else -1.0
        self.parts.append(Part(name, V - p0, F, rgba, p0, axis, signal, g))

    def _build(self):
        light = (0.80, 0.82, 0.84, 1)
        mid = (0.66, 0.68, 0.70, 1)
        dark = (0.18, 0.19, 0.21, 1)
        down, left = np.array([0, 0, -1.0]), np.array([0, 1.0, 0])
        # ---------- fuselage: super-elliptic sections, smooth width/height laws
        xs = np.concatenate([np.linspace(0, 0.12, 10)[:-1], np.linspace(0.12, 1.0, 30)])
        st = np.array([[0.0, 0.42, 0.46], [0.04, 0.50, 0.58], [0.12, 0.62, 0.74], [0.24, 0.98, 1.08],
                       [0.38, 1.20, 1.30], [0.55, 1.05, 1.12], [0.75, 0.72, 0.82],
                       [0.92, 0.36, 0.44], [1.0, 0.12, 0.16]])
        rings = []
        th = np.linspace(0, 2 * math.pi, 36, endpoint=False)
        for xf in xs:
            w = np.interp(xf, st[:, 0], st[:, 1]) / 2
            hgt = np.interp(xf, st[:, 0], st[:, 2]) / 2
            zc = np.interp(xf, [0, 0.4, 0.75, 1.0], [-0.05, 0.0, 0.12, 0.30])
            e = 2.6
            cy = np.sign(np.cos(th)) * np.abs(np.cos(th)) ** (2 / e)
            sz = np.sign(np.sin(th)) * np.abs(np.sin(th)) ** (2 / e)
            rings.append(self.m(xf * FUS_LENGTH + 0 * th, w * cy, zc + hgt * sz))
        V, F = loft(rings)
        self.parts.append(Part("fuselage", V, F, light, np.zeros(3)))
        # chin EO/IR ball (payload, x = 1.45 m)
        self.parts.append(Part("eoir", np.zeros((1, 3)), np.zeros((0, 3), int), dark,
                               self.m(1.55, 0.0, -0.62), kind="sphere:0.22"))
        self.parts.append(Part("eoir_mount", np.zeros((1, 3)), np.zeros((0, 3), int), mid,
                               self.m(1.55, 0.0, -0.48), kind="cyl:0.13:0.10"))
        # satcom hump and antennas
        self.parts.append(Part("satcom", np.zeros((1, 3)), np.zeros((0, 3), int), light,
                               self.m(2.9, 0.0, 0.62), kind="ellipsoid:0.75:0.45:0.18"))
        for i, (x, y) in enumerate(((3.9, 0.0), (5.0, 0.25), (5.0, -0.25))):
            self.parts.append(Part(f"antenna{i}", np.zeros((1, 3)), np.zeros((0, 3), int), dark,
                                   self.m(x, y, -0.45), kind="box:0.10:0.01:0.12"))
        # ---------- wing (fixed part) + control surfaces
        cut = AILERON.eta_out
        for side in (1, -1):
            V, F = self._surface(WING, 0.0, cut, 0.0, 0.80, side, n_span=16)
            self.parts.append(Part(f"wing_in{side}", V, F, light, np.zeros(3)))
            V, F = self._surface(WING, cut, 1.0, 0.0, 1.0, side, n_span=4)
            self.parts.append(Part(f"wing_tip{side}", V, F, light, np.zeros(3)))
            self._add_hinged(f"flap{side}", WING, FLAP, side, "flap", mid, down)
            # +da: right aileron TE up, left aileron TE down
            self._add_hinged(f"aileron{side}", WING, AILERON, side, "da", mid,
                             -down if side > 0 else down)
        # ---------- horizontal tail (T-tail)
        for side in (1, -1):
            V, F = self._surface(HTAIL, 0.0, 1.0, 0.0, 1 - ELEVATOR.chord_ratio, side, n_span=8)
            self.parts.append(Part(f"ht{side}", V, F, light, np.zeros(3)))
            V, F = self._surface(HTAIL, 0.0, ELEVATOR.eta_in, 1 - ELEVATOR.chord_ratio, 1.0, side, n_span=3)
            self.parts.append(Part(f"ht_root{side}", V, F, light, np.zeros(3)))
            self._add_hinged(f"elevator{side}", HTAIL, ELEVATOR, side, "de", mid, down)
        # ---------- fin + rudder (+dr: trailing edge to the left)
        V, F = self._surface(VTAIL, 0.0, 1.0, 0.0, 1 - RUDDER.chord_ratio, n_span=8)
        self.parts.append(Part("fin", V, F, light, np.zeros(3)))
        for e0, e1 in ((0.0, RUDDER.eta_in), (RUDDER.eta_out, 1.0)):
            V, F = self._surface(VTAIL, e0, e1, 1 - RUDDER.chord_ratio, 1.0, n_span=3)
            self.parts.append(Part(f"fin_ext{e0}", V, F, light, np.zeros(3)))
        self._add_hinged("rudder", VTAIL, RUDDER, 1, "dr", mid, left)
        # ---------- propeller (tractor) and spinner
        hub = self.m(-0.10, 0.0, -0.02)
        self.parts.append(Part("spinner", np.zeros((1, 3)), np.zeros((0, 3), int), dark,
                               hub + np.array([0.08, 0, 0]), kind="ellipsoid:0.22:0.16:0.16"))
        R = PROP_DIAMETER / 2
        blade_V, blade_F = [], []
        for b in range(3):
            ang = 2 * math.pi * b / 3
            r = np.linspace(0.12, R, 10)
            ch = 0.16 * (1 - 0.55 * (r / R) ** 2)
            ring = []
            for ri, ci in zip(r, ch):
                tw = math.radians(35 - 22 * ri / R)
                loc = np.array([[0.02 * math.sin(tw) * s, 0.0, 0.0] for s in (1, -1, -1, 1)])
                cc = np.array([ci / 2, ci / 2, -ci / 2, -ci / 2])
                th_ = np.array([0.012, -0.012, -0.012, 0.012])
                pts = np.stack([th_ + cc * math.sin(tw), np.full(4, ri), cc * math.cos(tw)], -1)
                c_, s_ = math.cos(ang), math.sin(ang)
                pts = pts @ np.array([[1, 0, 0], [0, c_, s_], [0, -s_, c_]])
                ring.append(pts)
            V, F = loft(ring)
            blade_F.append(F + sum(len(v) for v in blade_V))
            blade_V.append(V)
        self.parts.append(Part("prop", np.concatenate(blade_V), np.concatenate(blade_F), dark,
                               hub, np.array([1.0, 0, 0]), "prop", 1.0))
        self.parts.append(Part("prop_disc", np.zeros((1, 3)), np.zeros((0, 3), int),
                               (0.25, 0.25, 0.25, 0.18), hub + np.array([0.01, 0, 0]),
                               kind=f"disc:{R:.3f}"))
        # ---------- landing gear: leg (capsule) + wheel, folding about a hinge
        zg = -GEAR_AXIS_HEIGHT                     # wheel contact height, report frame
        rw = 0.20
        legs = [("nose", NOSE_GEAR_X, 0.0, -0.40, 0.0, np.array([0, 1.0, 0])),
                ("main_r", MAIN_GEAR_X, MAIN_GEAR_TRACK / 2, -0.45, 0.42, np.array([1.0, 0, 0])),
                ("main_l", MAIN_GEAR_X, -MAIN_GEAR_TRACK / 2, -0.45, -0.42, np.array([1.0, 0, 0]))]
        for name, xg, yg, ztop, ytop, axis in legs:
            top = self.m(xg, ytop, ztop)
            wheel = self.m(xg, yg, zg + rw)
            self.parts.append(Part(f"gear_{name}", np.stack([np.zeros(3), wheel - top]),
                                   np.zeros((0, 3), int), dark, top, axis, "gear", 1.0,
                                   kind=f"leg:{rw}"))

    # ---------------------------------------------------------------- MJCF
    def mjcf_assets(self):
        out = []
        for p in self.parts:
            if p.kind == "mesh":
                v = " ".join(f"{a:.4f}" for a in p.verts.ravel())
                f = " ".join(str(int(a)) for a in p.faces.ravel())
                out.append(f'<mesh name="m_{p.name}" vertex="{v}" face="{f}" inertia="shell"/>')
        return "\n".join(out)

    def mjcf_bodies(self):
        out = []
        for p in self.parts:
            rgba = " ".join(f"{c:.3f}" for c in p.rgba)
            g = f'contype="0" conaffinity="0" rgba="{rgba}" material="paint"'
            k = p.kind.split(":")
            if k[0] == "mesh":
                geom = f'<geom type="mesh" mesh="m_{p.name}" {g}/>'
            elif k[0] == "sphere":
                geom = f'<geom type="sphere" size="{k[1]}" {g}/>'
            elif k[0] == "ellipsoid":
                geom = f'<geom type="ellipsoid" size="{k[1]} {k[2]} {k[3]}" {g}/>'
            elif k[0] == "cyl":
                geom = f'<geom type="cylinder" size="{k[1]} {k[2]}" {g}/>'
            elif k[0] == "box":
                geom = f'<geom type="box" size="{k[1]} {k[2]} {k[3]}" {g}/>'
            elif k[0] == "disc":
                geom = (f'<geom type="cylinder" size="{k[1]} 0.005" euler="0 90 0" '
                        f'contype="0" conaffinity="0" rgba="{rgba}"/>')
            elif k[0] == "leg":
                d = p.verts[1]
                geom = (f'<geom type="capsule" fromto="0 0 0 {d[0]:.3f} {d[1]:.3f} {d[2]:.3f}" '
                        f'size="0.045" {g}/>'
                        f'<geom type="cylinder" size="{k[1]} 0.07" pos="{d[0]:.3f} {d[1]:.3f} {d[2]:.3f}" '
                        f'euler="90 0 0" contype="0" conaffinity="0" rgba="0.08 0.08 0.08 1"/>')
            out.append(f'<body name="b_{p.name}" mocap="true">{geom}</body>')
        return "\n".join(out)

    # ------------------------------------------------------------- poses
    def poses(self, pos_world, R_world, signals):
        """World pose (pos, quat wxyz) of every part.

        signals: dict with de, da, dr [rad], flap [deg], gear (0 up .. 1 down),
        prop [rad, blade angle].
        """
        res = []
        for p in self.parts:
            Rl = np.eye(3)
            if p.hinge is not None:
                if p.signal == "gear":
                    fold = (1.0 - signals["gear"]) * math.radians(95)
                    Rl = _rot(p.hinge, fold if "nose" in p.name else
                              (fold if "main_r" in p.name else -fold) * 1.0)
                    if "nose" in p.name:
                        Rl = _rot(p.hinge, -fold)       # nose leg folds forward
                else:
                    val = signals[p.signal]
                    if p.signal == "flap":
                        val = math.radians(val)
                    Rl = _rot(p.hinge, p.gain * val)
            Rw = R_world @ Rl
            pw = pos_world + R_world @ p.origin
            if p.signal == "gear" and signals["gear"] < 0.03:
                pw = pw - np.array([0.0, 0.0, 1.0e4])    # stowed: doors closed
            res.append((pw, mat2quat(Rw)))
        return res


def _rot(axis, ang):
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


def mat2quat(R):
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    if tr > 0:
        s = math.sqrt(tr + 1.0) * 2
        return np.array([0.25 * s, (R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s])
    i = int(np.argmax([R[0, 0], R[1, 1], R[2, 2]]))
    if i == 0:
        s = math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2]) * 2
        return np.array([(R[2, 1] - R[1, 2]) / s, 0.25 * s, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s])
    if i == 1:
        s = math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2]) * 2
        return np.array([(R[0, 2] - R[2, 0]) / s, (R[0, 1] + R[1, 0]) / s, 0.25 * s, (R[1, 2] + R[2, 1]) / s])
    s = math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1]) * 2
    return np.array([(R[1, 0] - R[0, 1]) / s, (R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, 0.25 * s])


def world_rotation(phi, theta, psi):
    """Body(FLU) -> world(NWU) rotation from the logged Euler angles."""
    cph, sph = math.cos(phi), math.sin(phi)
    cth, sth = math.cos(theta), math.sin(theta)
    cps, sps = math.cos(psi), math.sin(psi)
    R_ned = np.array([
        [cth * cps, sph * sth * cps - cph * sps, cph * sth * cps + sph * sps],
        [cth * sps, sph * sth * sps + cph * cps, cph * sth * sps - sph * cps],
        [-sth, sph * cth, cph * cth]])
    return T @ R_ned @ T
