"""Geometry and mass properties of the converged MALE UAV.

All numbers come from ``Final_report.pdf`` (Sections 5, 7, 9, 10, 11) and from
the OpenVSP model ``calculations/Study05_UAV.vsp3``.

Geometry frame ("report frame")
-------------------------------
x : aft, measured from the fuselage nose            [m]
y : to the right wing tip                           [m]
z : up, measured from the fuselage axis             [m]

The OpenVSP file places the wing and both tail surfaces 0.46 m further aft
(wing root leading edge at x = 2.12 m) than the final mass/CG table of the
report (Table 18, wing root leading edge at x = 1.660 m).  The tail arm
(4.58 m) is identical in both.  Because the flight-dynamics model only needs
the position of each surface *relative to the CG*, the report frame is used
everywhere and the OpenVSP surface stations are shifted by -0.46 m.

Body frame (used by the equations of motion)
--------------------------------------------
Standard aerospace FRD frame with its origin at the CG:
x_b forward, y_b right, z_b down.  A point (x, y, z) of the report frame maps
to x_b = x_cg - x,  y_b = y,  z_b = -(z - z_cg).
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

G0 = 9.80665          # m/s^2
VSP_SHIFT = -0.46     # OpenVSP surface x-stations -> report frame


# --------------------------------------------------------------------------
# Lifting surfaces
# --------------------------------------------------------------------------
@dataclass
class Surface:
    """A straight-tapered lifting surface described by its root and tip."""
    name: str
    x_le_root: float          # leading edge of the root chord, report frame [m]
    z_root: float             # chord-plane height of the root [m]
    semi_span: float          # root-to-tip length of one panel [m]
    c_root: float
    c_tip: float
    sweep_le_deg: float
    incidence_deg: float = 0.0
    camber: float = 0.0       # NACA 4-digit max camber (fraction of chord)
    camber_pos: float = 0.4   # NACA 4-digit position of max camber
    thickness: float = 0.12
    vertical: bool = False    # True for the fin (span runs along +z)
    symmetric: bool = True    # mirrored about the y = 0 plane

    @property
    def taper(self) -> float:
        return self.c_tip / self.c_root

    @property
    def area(self) -> float:
        a = 0.5 * (self.c_root + self.c_tip) * self.semi_span
        return 2 * a if self.symmetric else a

    @property
    def span(self) -> float:
        return 2 * self.semi_span if self.symmetric else self.semi_span

    @property
    def mac(self) -> float:
        lam = self.taper
        return 2.0 / 3.0 * self.c_root * (1 + lam + lam ** 2) / (1 + lam)

    @property
    def y_mac(self) -> float:
        """Spanwise station of the MAC measured from the root, one panel."""
        lam = self.taper
        return self.semi_span / 3.0 * (1 + 2 * lam) / (1 + lam)

    @property
    def x_le_mac(self) -> float:
        return self.x_le_root + self.y_mac * np.tan(np.radians(self.sweep_le_deg))

    @property
    def x_quarter_mac(self) -> float:
        return self.x_le_mac + 0.25 * self.mac

    def chord(self, eta: float | np.ndarray) -> np.ndarray:
        """Chord at non-dimensional station eta = s / semi_span (0 root, 1 tip)."""
        return self.c_root + (self.c_tip - self.c_root) * np.asarray(eta)


@dataclass
class ControlSurface:
    surface: str              # name of the parent Surface
    eta_in: float             # inboard edge, fraction of semi-span
    eta_out: float            # outboard edge
    chord_ratio: float        # cf / c
    max_up_deg: float         # trailing edge up (negative deflection) limit
    max_down_deg: float       # trailing edge down (positive deflection) limit


# Wing: OpenVSP section 2 (root 1.623 m, tip 0.730 m, semi-span 11.765 m,
# no sweep, no dihedral), NACA 4415, incidence +2.06 deg (report eq. 57).
WING = Surface("wing", x_le_root=2.12 + VSP_SHIFT, z_root=0.50, semi_span=11.765,
               c_root=1.623, c_tip=0.730, sweep_le_deg=0.0, incidence_deg=2.06,
               camber=0.04, camber_pos=0.4, thickness=0.15)
# Horizontal tail: NACA 0009, LE sweep 5 deg, incidence -2.77 deg (eq. 58).
HTAIL = Surface("htail", x_le_root=6.70 + VSP_SHIFT, z_root=3.10, semi_span=2.16,
                c_root=1.157, c_tip=0.579, sweep_le_deg=5.0, incidence_deg=-2.77,
                thickness=0.09)
# Vertical tail: NACA 0009, LE sweep 25 deg, height 2.95 m.
VTAIL = Surface("vtail", x_le_root=5.32 + VSP_SHIFT, z_root=0.20, semi_span=2.95,
                c_root=2.46, c_tip=1.46, sweep_le_deg=25.0, thickness=0.09,
                vertical=True, symmetric=False)

# Control surfaces (report Section 9).  Ailerons: y = 5.88 .. 10.59 m, 20 %
# chord, +/-25 deg.  Elevator: 90 % of HT span, 35 % chord, +25 deg up /
# -15 deg down.  Rudder: 85 % of fin height, 30 % chord, +/-25 deg.
# Flaps: single slotted, inboard of the ailerons (60 % of S_ref is flapped).
AILERON = ControlSurface("wing", 5.88 / 11.765, 10.59 / 11.765, 0.20, 25.0, 25.0)
FLAP = ControlSurface("wing", 0.0, 5.88 / 11.765, 0.20, 0.0, 40.0)
ELEVATOR = ControlSurface("htail", 0.10, 1.00, 0.35, 25.0, 15.0)
RUDDER = ControlSurface("vtail", 0.05, 0.90, 0.30, 25.0, 25.0)

# Fuselage (OpenVSP): length 7.94 m, elliptic stations (x/L, width, height).
FUS_LENGTH = 7.94
FUS_STATIONS = np.array([
    # x/L    width   height
    [0.00,   0.00,   0.00],
    [0.12,   0.55,   0.65],
    [0.38,   1.20,   1.30],
    [0.75,   0.72,   0.82],
    [1.00,   0.00,   0.00],
])

PROP_DIAMETER = 1.90
PROP_X = -0.10
P_RATED_W = 220.0 * 745.7          # installed rating, sea level [W]

# Landing gear (report Section 2.5): nose gear x = 1.25 m, main gear
# x = 2.30 m, track 2.00 m, fuselage axis 1.18 m above the ground.
GEAR_AXIS_HEIGHT = 1.18
NOSE_GEAR_X = 1.25
MAIN_GEAR_X = 2.30
MAIN_GEAR_TRACK = 2.00

S_REF = 27.683
B_REF = 23.53
C_REF = 1.233


# --------------------------------------------------------------------------
# Mass properties
# --------------------------------------------------------------------------
@dataclass
class MassItem:
    name: str
    mass: float
    x: float
    y: float = 0.0
    z: float = 0.0
    size: tuple = (0.0, 0.0, 0.0)   # solid box dimensions (Lx, Ly, Lz) [m]


def _wing_strips(m_total: float, surf: Surface, x_target: float, n: int = 40):
    """Distribute a surface mass over spanwise strips, proportional to area."""
    eta = (np.arange(n) + 0.5) / n
    ds = surf.semi_span / n
    c = surf.chord(eta)
    w = c * ds
    w = w / w.sum() * (m_total / 2.0)
    s = eta * surf.semi_span
    x = surf.x_le_root + s * np.tan(np.radians(surf.sweep_le_deg)) + 0.40 * c
    x = x + (x_target - np.sum(w * x) / np.sum(w))     # match table centroid
    items = []
    for side in (-1, 1):
        for wi, xi, si, ci in zip(w, x, s, c):
            if surf.vertical:
                items.append(MassItem(surf.name, wi, xi, 0.0, surf.z_root + si,
                                      (0.6 * ci, 0.1, ds)))
            else:
                items.append(MassItem(surf.name, wi, xi, side * si, surf.z_root,
                                      (0.6 * ci, ds, 0.12 * ci)))
        if surf.vertical:
            break
    if surf.vertical:   # single panel carries the whole mass
        for it in items:
            it.mass *= 2.0
    return items


def mass_items(payload: bool = True, fuel_fraction: float = 1.0) -> list[MassItem]:
    """Component list of report Table 18 (MTOW, tractor layout).

    Masses and x-stations are the table values; the y, z positions and box
    sizes are engineering estimates used only for the moments of inertia.
    """
    fuel = 311.84 * fuel_fraction
    items = [
        MassItem("engine group", 238.30, 0.850, 0.0, 0.00, (0.90, 0.75, 0.65)),
        MassItem("nose gear", 23.88, 1.250, 0.0, -0.45, (0.40, 0.25, 0.40)),
        MassItem("avionics", 83.60, 1.900, 0.0, 0.05, (0.50, 0.60, 0.40)),
        MassItem("fuel", fuel, 2.091, 0.0, 0.05, (0.80, 0.95, 0.70)),
        MassItem("main gear L", 22.035, 2.300, -0.60, -0.35, (0.40, 0.30, 0.40)),
        MassItem("main gear R", 22.035, 2.300, 0.60, -0.35, (0.40, 0.30, 0.40)),
        MassItem("other systems", 259.32, 2.510, 0.0, 0.00, (1.60, 0.90, 0.70)),
    ]
    if payload:
        items.append(MassItem("payload", 150.0, 1.450, 0.0, -0.50, (0.60, 0.60, 0.55)))
    # Wing group 281.39 kg at x = 2.153 m includes the 44.07 kg main gear.
    m_wing = 281.39 - 44.07
    x_wing = (281.39 * 2.153 - 44.07 * 2.30) / m_wing
    items += _wing_strips(m_wing, WING, x_wing)
    items += _wing_strips(10.90, HTAIL, 7.600, n=10)
    items += _wing_strips(22.79, VTAIL, 7.350, n=10)
    # Fuselage structure as a thin shell spread along the body (x = 3.57 m).
    xs = np.linspace(0.2, 7.6, 25)
    xs = xs + (3.57 - xs.mean())
    for xi in xs:
        items.append(MassItem("fuselage", 82.48 / len(xs), xi, 0.0, 0.0, (0.30, 1.0, 1.0)))
    return items


@dataclass
class MassProperties:
    mass: float
    cg: np.ndarray            # report frame [m]
    inertia: np.ndarray       # 3x3 about the CG, body FRD axes [kg m^2]

    @property
    def Ixx(self):
        return self.inertia[0, 0]

    @property
    def Iyy(self):
        return self.inertia[1, 1]

    @property
    def Izz(self):
        return self.inertia[2, 2]

    @property
    def Ixz(self):
        """Product of inertia  Ixz = integral(x_b z_b dm)."""
        return -self.inertia[0, 2]


def mass_properties(items: list[MassItem] | None = None) -> MassProperties:
    """Parallel-axis build-up of mass, CG and inertia tensor.

    Each item is a solid box: I_own = m/12 diag(Ly^2+Lz^2, Lx^2+Lz^2, Lx^2+Ly^2),
    then  I_cg = sum( I_own + m (|r|^2 E - r r^T) )  with r the body-axis
    position of the item relative to the CG.
    """
    items = items if items is not None else mass_items()
    m = np.array([it.mass for it in items])
    p = np.array([[it.x, it.y, it.z] for it in items])
    M = m.sum()
    cg = (m[:, None] * p).sum(0) / M
    I = np.zeros((3, 3))
    for it, mi, pi in zip(items, m, p):
        r = np.array([cg[0] - pi[0], pi[1] - cg[1], -(pi[2] - cg[2])])   # FRD
        Lx, Ly, Lz = it.size
        I_own = mi / 12.0 * np.diag([Ly ** 2 + Lz ** 2, Lx ** 2 + Lz ** 2, Lx ** 2 + Ly ** 2])
        I += I_own + mi * (r @ r * np.eye(3) - np.outer(r, r))
    return MassProperties(M, cg, I)


@dataclass
class Aircraft:
    """Everything the flight model needs about the airframe."""
    mp: MassProperties = field(default_factory=mass_properties)
    S: float = S_REF
    b: float = B_REF
    c: float = C_REF

    @property
    def cg(self) -> np.ndarray:
        return self.mp.cg

    @property
    def cg_mac(self) -> float:
        """CG position as a fraction of the MAC, from the MAC leading edge."""
        return (self.mp.cg[0] - WING.x_le_mac) / self.c

    def body(self, x, y, z):
        """Report-frame point -> body FRD coordinates about the CG."""
        cg = self.mp.cg
        return np.array([cg[0] - x, y, -(z - cg[2])])


if __name__ == "__main__":
    mp = mass_properties()
    print(f"mass {mp.mass:.1f} kg, CG x {mp.cg[0]:.3f} m (report 2.091), z {mp.cg[2]:.3f} m")
    print("x_cg / MAC from MAC LE:", (mp.cg[0] - WING.x_le_mac) / C_REF)
    print("Ixx Iyy Izz Ixz:", mp.Ixx, mp.Iyy, mp.Izz, mp.Ixz)
    print("wing MAC", WING.mac, "x_le_mac", WING.x_le_mac, "x_c/4", WING.x_quarter_mac)
    print("HT MAC", HTAIL.mac, "x_c/4", HTAIL.x_quarter_mac, "tail arm", HTAIL.x_quarter_mac - WING.x_quarter_mac)
    print("areas", WING.area, HTAIL.area, VTAIL.area)
