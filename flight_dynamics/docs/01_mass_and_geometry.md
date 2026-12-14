# 1. Geometry, mass, centre of gravity and inertia

Code: [`male_uav/aircraft.py`](../male_uav/aircraft.py)

The flight model starts from the converged design in `Final_report.pdf` and the
OpenVSP model `calculations/Study05_UAV.vsp3`. Nothing is re-designed here; the
numbers are read from those two sources.

## 1.1 Reference frames

| Frame | Origin | Axes | Used for |
|---|---|---|---|
| Report frame | fuselage nose | $x$ aft, $y$ right, $z$ up | geometry, mass table |
| Body frame (FRD) | centre of gravity | $x$ forward, $y$ right wing, $z$ down | equations of motion |
| NED | runway threshold | North, East, Down | position, wind |

A point $(x, y, z)$ in the report frame has the body-frame position

$$
\mathbf r_b = \begin{bmatrix} x_{cg} - x \\ y - y_{cg} \\ -(z - z_{cg}) \end{bmatrix}.
$$

## 1.2 Reference geometry

| Quantity | Symbol | Value | Source |
|---|---|---|---|
| Wing area | $S$ | 27.683 m² | report, OpenVSP |
| Span | $b$ | 23.53 m | report |
| Mean aerodynamic chord | $\bar c$ | 1.233 m | report |
| Aspect ratio | $A = b^2/S$ | 20.0 | |
| Root / tip chord | $c_r, c_t$ | 1.623 / 0.730 m | OpenVSP |
| Wing incidence | $i_w$ | +2.06° | report eq. 57 |
| Tail incidence | $i_t$ | −2.77° | report eq. 58 |
| Fuselage length | $L_f$ | 7.94 m | OpenVSP |

**Mean aerodynamic chord, step by step.** For a straight tapered wing with
taper ratio $\lambda = c_t / c_r$,

$$
\bar c = \frac{2}{3} c_r \frac{1 + \lambda + \lambda^2}{1 + \lambda}.
$$

With $\lambda = 0.730/1.623 = 0.4498$:

$$
\bar c = \frac{2}{3}(1.623)\frac{1 + 0.4498 + 0.2023}{1.4498} = 1.082 \times 1.1395 = 1.233\ \text{m},
$$

which is the report value.

> **Note on the OpenVSP position.** The OpenVSP file puts the wing and both
> tail surfaces 0.46 m further aft (wing root leading edge at $x = 2.12$ m)
> than the mass table of the report (Table 18, wing root leading edge at
> $x = 1.660$ m). The model uses the report position, because the CG and the
> static margin in the report are computed with it. The constant `VSP_SHIFT`
> in `aircraft.py` holds this offset.

## 1.3 Mass and centre of gravity

The component masses and $x$ stations are those of report Table 18 (MTOW,
tractor layout). The $y$, $z$ positions and the box size of each item are
engineering estimates; they only affect the moments of inertia.

| Item | Mass [kg] | $x$ [m] |
|---|---:|---:|
| Engine group | 238.30 | 0.850 |
| Nose gear | 23.88 | 1.250 |
| Payload | 150.00 | 1.450 |
| Avionics | 83.60 | 1.900 |
| Fuel | 311.84 | 2.091 |
| Wing (incl. main gear 44.07 kg) | 281.39 | 2.153 |
| Other systems | 259.32 | 2.510 |
| Fuselage | 82.48 | 3.570 |
| Vertical tail | 22.79 | 7.350 |
| Horizontal tail | 10.90 | 7.600 |
| **Total** | **1464.50** | **2.091** |

The CG is the mass-weighted mean position:

$$
x_{cg} = \frac{\sum_i m_i x_i}{\sum_i m_i}.
$$

**Numeric check.** $\sum m_i x_i = 3062.3$ kg·m and $\sum m_i = 1464.5$ kg, so
$x_{cg} = 3062.3 / 1464.5 = 2.091$ m.

As a fraction of the MAC, with the MAC leading edge at $x_{LE,\bar c} = 1.660$ m:

$$
h = \frac{x_{cg} - x_{LE,\bar c}}{\bar c} = \frac{2.091 - 1.660}{1.233} = 0.350.
$$

> **Note.** The report text calls this CG position "25 % MAC", but the numbers
> of Table 18 put it at 35 % MAC. The model uses the table numbers. This
> difference is worth checking in the report.

## 1.4 Moments of inertia

The report gives no inertia tensor, so it is built up from the component list.
Each item is a solid box of size $L_x \times L_y \times L_z$ with its own inertia

$$
\mathbf I_{own} = \frac{m}{12}\,\mathrm{diag}\left(L_y^2 + L_z^2,\; L_x^2 + L_z^2,\; L_x^2 + L_y^2\right),
$$

and the parallel-axis theorem moves it to the CG:

$$
\mathbf I_{cg} = \sum_i \left[\mathbf I_{own,i} + m_i\left(|\mathbf r_i|^2 \mathbf E - \mathbf r_i \mathbf r_i^T\right)\right].
$$

The wing and both tails are split into 40 and 10 spanwise strips so that the
mass is spread along the span; this is what makes $I_{xx}$ large on a
23.5 m wing.

**Numeric example (engine group, pitch inertia).** $m = 238.3$ kg,
$\mathbf r_b = (2.091 - 0.850,\ 0,\ 0.073) = (1.241, 0, 0.073)$ m, box
$0.90 \times 0.75 \times 0.65$ m.

$$
I_{yy,own} = \frac{238.3}{12}(0.90^2 + 0.65^2) = 24.5\ \text{kg m}^2,
\qquad
m(r_x^2 + r_z^2) = 238.3(1.241^2 + 0.073^2) = 368.3\ \text{kg m}^2.
$$

The engine alone gives 392.8 kg·m², about 16 % of the total $I_{yy}$.

**Result (MTOW, body axes about the CG):**

| | Value [kg m²] |
|---|---:|
| $I_{xx}$ | 9290.5 |
| $I_{yy}$ | 2480.8 |
| $I_{zz}$ | 11129.5 |
| $I_{xz}$ | 434.5 |

These are estimates. They should be replaced by CAD values when a structural
model exists; every result that follows uses them.

## 1.5 Landing gear

From report Section 2.5: nose gear at $x = 1.25$ m, main gear at
$x = 2.30$ m, track 2.00 m, fuselage axis 1.18 m above the ground.

The static load on the nose wheel follows from moments about the main gear:

$$
f_{nose} = \frac{x_{main} - x_{cg}}{x_{main} - x_{nose}} = \frac{2.30 - 2.091}{2.30 - 1.25} = 0.199.
$$

With $W = mg = 1464.5 \times 9.807 = 14\,362$ N, the nose wheel carries
$0.199 \times 14\,362 = 2\,858$ N and each main wheel 5\,752 N. Each strut is
a spring–damper sized for a 5 cm static deflection:

$$
k_{nose} = \frac{2\,858}{0.05} = 57\,160\ \text{N/m}, \qquad
c = 2\zeta\sqrt{k\,m_{leg}},\ \ \zeta = 0.6 .
$$

The spring is progressive (oleo-like): it equals $k\delta$ at the static
deflection and is three times stiffer at twice that deflection,

$$
N = k\,\delta\,\tfrac12\left(1 + (\delta/\delta_s)^2\right) + c\,\dot\delta .
$$
