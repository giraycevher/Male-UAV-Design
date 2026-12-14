# 2. Aerodynamic model

Code: [`male_uav/vlm.py`](../male_uav/vlm.py),
[`male_uav/aero_database.py`](../male_uav/aero_database.py),
[`male_uav/aerodynamics.py`](../male_uav/aerodynamics.py)
Data: [`results/aero_derivatives.json`](../results/aero_derivatives.json)

A flight simulation needs forces and moments at any angle of attack, sideslip,
rotation rate and control deflection. The report gives the lift curve, the
pitching moment at zero lift and the drag polar from Flow5 and OpenVSP. It does
not give the damping and lateral-directional derivatives, so these come from a
vortex-lattice model of the same geometry. The order of priority is:

1. report values (Flow5, viscous): $C_{L_0}$, $C_{L_\alpha}$, $C_{m_0}$, drag polar, $C_{L_{max}}$;
2. vortex-lattice method (VLM) for every derivative the report does not give;
3. semi-empirical fuselage corrections, because the VLM has no body.

## 2.1 Vortex-lattice method

Each lifting surface (wing, horizontal tail, fin) is divided into panels: 28
spanwise × 5 chordwise panels per wing half, 10 × 5 on each tail half and on
the fin, 430 panels in total. The chordwise breaks sit on the hinge lines, so
every control surface is made of whole panels. Every panel carries a horseshoe vortex: a bound
segment on its quarter-chord line and two trailing legs that run to infinity
downstream. The control point sits at the three-quarter chord.

**Step 1, induced velocity of one segment** (Biot–Savart, from point
$\mathbf P_1$ to $\mathbf P_2$ with unit circulation, at point $\mathbf P$):

$$
\mathbf v = \frac{1}{4\pi}\,\frac{\mathbf r_1 \times \mathbf r_2}{|\mathbf r_1 \times \mathbf r_2|^2}
\left(\frac{\mathbf r_0\cdot\mathbf r_1}{|\mathbf r_1|} - \frac{\mathbf r_0\cdot\mathbf r_2}{|\mathbf r_2|}\right),
\quad \mathbf r_0 = \mathbf P_2 - \mathbf P_1,\ \mathbf r_{1,2} = \mathbf P - \mathbf P_{1,2}.
$$

**Step 2, flow tangency.** At each control point $i$ the total normal velocity
must vanish:

$$
\sum_j A_{ij}\,\Gamma_j = -\mathbf V_\infty(\mathbf P_i)\cdot\mathbf n_i,
\qquad A_{ij} = \mathbf v_{ij}\cdot\mathbf n_i .
$$

The free stream at a point includes the rotation of the aircraft,
$\mathbf V_\infty(\mathbf P) = -(\mathbf V + \boldsymbol\omega\times\mathbf r)$, which is how
the rate derivatives ($C_{m_q}$, $C_{l_p}$, …) are obtained. Camber (NACA 4415)
and control deflections are modelled by rotating the panel normals $\mathbf n_i$.

**Step 3, forces** (Kutta–Joukowski on each bound segment of length vector $\mathbf l_j$):

$$
\mathbf F_j = \rho\,\Gamma_j\,\mathbf V_{local,j}\times\mathbf l_j,
\qquad \mathbf M = \sum_j (\mathbf r_j - \mathbf r_{cg})\times\mathbf F_j .
$$

**Step 4, derivatives** by central differences, for example
$C_{L_\alpha} = [C_L(+0.5°) - C_L(-0.5°)]/(1°)$ in radians.

### Validation

**Hand check, wing alone.** For a straight wing the Helmbold formula gives

$$
C_{L_\alpha} = \frac{2\pi A}{2 + \sqrt{A^2 + 4}} .
$$

With $A = 23.53^2 / 27.683 = 20.0$:

$$
C_{L_\alpha} = \frac{2\pi(20.0)}{2 + \sqrt{400 + 4}} = \frac{125.66}{22.10} = 5.686\ \text{rad}^{-1}.
$$

The VLM gives 5.594 rad⁻¹, 1.6 % lower (the VLM sees the real taper).

| Quantity | This model (VLM) | Report (Flow5) | Difference |
|---|---:|---:|---:|
| Wing $C_{L_\alpha}$ [1/rad] | 5.594 | 5.712 | −2.1 % |
| Aircraft $C_{L_\alpha}$ [1/rad] | 6.070 | 6.221 | −2.4 % |
| $C_L$ at $\alpha = 0$ | 0.570 | 0.561 | +0.009 |
| Downwash gradient $d\varepsilon/d\alpha$ | 0.206 | 0.182 | +0.024 |
| Neutral point $h_n$ (wing + tail) | 0.544 | 0.564 | −0.020 |

The agreement is good for an inviscid method, so the VLM can be trusted for the
derivatives the report does not have.

## 2.2 Fuselage corrections

**Pitch (Multhopp strip method).** Each fuselage strip of width $w(x)$ adds a
destabilising moment proportional to the local upwash of the wing:

$$
C_{m_\alpha,f} = \frac{\pi}{2 S \bar c}\int_0^{L_f} w(x)^2\,\frac{d\varepsilon_u}{d\alpha}(x)\,dx .
$$

The upwash gradient $d\varepsilon_u/d\alpha$ is taken from the VLM wake itself
(induced velocity at points on the fuselage axis), and set to zero where the
wing passes through the body. Result: $C_{m_\alpha,f} = +0.099$ rad⁻¹.

**Yaw** (Raymer eq. 16.48) and **side force** (DATCOM 5.2.1.1):

$$
C_{n_\beta,f} = -1.3\,\frac{V_f}{S b}\,\frac{D_f}{W_f} = -0.0091,
\qquad
C_{Y_\beta,f} = -2K_i\frac{S_0}{S} = -0.079 .
$$

**Roll, high-wing effect** (DATCOM 5.2.2.1): $C_{l_\beta,wb} = -0.012$.

## 2.3 Final derivative set

The model keeps the Flow5 lift slope and uses the VLM only for the *position*
of the neutral point:

$$
C_{m_\alpha} = C_{m_\alpha,VLM}\,\frac{C_{L_\alpha,Flow5}}{C_{L_\alpha,VLM}} + C_{m_\alpha,f}
= -1.1813\times\frac{6.2207}{6.0697} + 0.0992 = -1.1115\ \text{rad}^{-1}.
$$

**Neutral point and static margin.** From $C_{m_\alpha} = C_{L_\alpha}(h - h_n)$:

$$
h_n = h - \frac{C_{m_\alpha}}{C_{L_\alpha}} = 0.350 - \frac{-1.1115}{6.2207} = 0.528,
\qquad
SM = h_n - h = 0.179 = 17.9\ \%.
$$

The fuselage moves the neutral point forward by 1.6 % MAC compared with the
wing + tail value. 17.9 % is a comfortable margin for an autonomous aircraft.

**Angle-of-attack rate terms** (downwash lag, Etkin & Reid §5.6). The tail
sees the downwash that the wing shed $l_t/V$ seconds earlier:

$$
C_{L_{\dot\alpha}} = 2a_t\,\eta_t\,V_H\,\frac{d\varepsilon}{d\alpha},
\qquad
C_{m_{\dot\alpha}} = -2a_t\,\eta_t\,V_H\,\frac{l_t}{\bar c}\,\frac{d\varepsilon}{d\alpha}.
$$

With $a_t = 4.181$ rad⁻¹ (tail lift slope on its own area, from the VLM),
$\eta_t = 0.95$, $V_H = 0.503$, $l_t = 4.458$ m, $d\varepsilon/d\alpha = 0.206$:

$$
C_{L_{\dot\alpha}} = 2(4.181)(0.95)(0.503)(0.206) = 0.824,
\qquad
C_{m_{\dot\alpha}} = -0.824\times\frac{4.458}{1.233} = -2.98 .
$$

Control derivatives from the inviscid VLM are multiplied by 0.85 to account
for the viscous loss of flap effectiveness.

| Longitudinal | Value | Lateral-directional | Value |
|---|---:|---|---:|
| $C_{L_0}$ | 0.561 | $C_{Y_\beta}$ | −0.602 |
| $C_{L_\alpha}$ | 6.221 | $C_{l_\beta}$ | −0.046 |
| $C_{L_q}$ | 8.63 | $C_{n_\beta}$ | 0.078 |
| $C_{L_{\dot\alpha}}$ | 0.82 | $C_{l_p}$ | −0.663 |
| $C_{L_{\delta_e}}$ | 0.282 | $C_{n_p}$ | −0.054 |
| $C_{m_0}$ (about CG) | 0.051 | $C_{l_r}$ | 0.167 |
| $C_{m_\alpha}$ | −1.112 | $C_{n_r}$ | −0.039 |
| $C_{m_q}$ | −16.93 | $C_{l_{\delta_a}}$ | 0.271 |
| $C_{m_{\dot\alpha}}$ | −2.98 | $C_{n_{\delta_a}}$ | −0.006 |
| $C_{m_{\delta_e}}$ | −1.021 | $C_{Y_{\delta_r}}$ | 0.288 |
| | | $C_{n_{\delta_r}}$ | −0.056 |

All derivatives are per radian, with rates non-dimensionalised as
$\hat p = pb/2V$, $\hat q = q\bar c/2V$, $\hat r = rb/2V$.

> **Note.** The wing has no dihedral, so $C_{l_\beta}$ comes only from the high
> wing position and the fin. The weak dihedral effect makes the spiral mode
> unstable (Section 4). The autopilot holds the bank angle, so this does not
> matter in flight (Section 4.3 works out the stability condition).

## 2.4 Nonlinear coefficient model

At run time the coefficients are built in stability axes:

$$
\begin{aligned}
C_L &= (1-\sigma)\left(C_{L_0} + \Delta C_{L,flap} + C_{L_\alpha}\alpha\right) + \sigma\,C_{L,fp}
+ C_{L_q}\hat q + C_{L_{\dot\alpha}}\hat{\dot\alpha} + C_{L_{\delta_e}}\delta_e \\
C_D &= C_{D_{min}} + K(C_L - C_{L_{dm}})^2 + \Delta C_{D,flap} + \Delta C_{D,gear} + 0.30\,\beta^2 \\
C_m &= C_{m_0} + C_{m_\alpha}\alpha + C_{m_q}\hat q + C_{m_{\dot\alpha}}\hat{\dot\alpha} + C_{m_{\delta_e}}\delta_e + \Delta C_{m,flap}
\end{aligned}
$$

and the same linear form for $C_Y$, $C_l$, $C_n$ in $\beta$, $\hat p$, $\hat r$, $\delta_a$, $\delta_r$.

**Stall.** The linear lift is blended into a flat-plate value
$C_{L,fp} = 2\,\mathrm{sign}(\alpha)\sin^2\alpha\cos\alpha$ with the sigmoid

$$
\sigma(\alpha) = \frac{1 + e^{-M(\alpha-\alpha_0)} + e^{M(\alpha+\alpha_0)}}{\left(1 + e^{-M(\alpha-\alpha_0)}\right)\left(1 + e^{M(\alpha+\alpha_0)}\right)},
\quad M = 30 .
$$

The blend angle $\alpha_0$ is found by bisection so that the peak of $C_L(\alpha)$
equals the report $C_{L_{max}}$: 1.425 clean, 1.917 with 15° flap, 2.127 with 40° flap.

**Drag polar** (report eq. 53): $C_{D_0} = 0.01605$, $e = 0.90$,

$$
K = \frac{1}{\pi e A} = \frac{1}{\pi(0.90)(20.0)} = 0.01768,
\qquad
C_{D_{min}} = C_{D_0} - K C_{L_{dm}}^2 = 0.01605 - 0.01768(0.05)^2 = 0.01601 .
$$

**Numeric example (cruise, $C_L = 0.653$):**

$$
C_D = 0.01601 + 0.01768(0.653 - 0.05)^2 = 0.01601 + 0.00643 = 0.02244,
\qquad L/D = 29.1 .
$$

The report gives $(L/D)_{max} = 31.4$; cruise at 70 KCAS is slightly faster
than the best-L/D speed, so 29 is consistent.

**Flaps** (report Section 6.4): the lift increment at constant $\alpha$ equals
the $C_{L_{max}}$ increment of each setting, 0.491 at 15° and 0.702 at 40°.
**Gear:** $\Delta C_D = 0.010$ (extended tricycle gear, $D/q \approx 0.28$ m²).

**From coefficients to forces.** With $\bar q = \tfrac12\rho V_a^2$, the stability-axis
lift and drag are rotated to body axes:

$$
X = \bar q S(-C_D\cos\alpha + C_L\sin\alpha),\quad
Z = \bar q S(-C_D\sin\alpha - C_L\cos\alpha),\quad
Y = \bar q S\,C_Y,
$$

$$
L = \bar q S b(C_l\cos\alpha - C_n\sin\alpha),\quad
M = \bar q S\bar c\,C_m,\quad
N = \bar q S b(C_l\sin\alpha + C_n\cos\alpha).
$$
