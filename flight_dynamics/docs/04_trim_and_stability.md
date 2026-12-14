# 4. Trim, linearisation and dynamic modes

Code: [`male_uav/trim.py`](../male_uav/trim.py),
[`scripts/run_analysis.py`](../scripts/run_analysis.py)
Data: [`results/trim_table.json`](../results/trim_table.json),
[`results/modes.json`](../results/modes.json)

## 4.1 Trim

A trim point is a state in which the aircraft flies steadily: no linear or
angular acceleration. For wings-level flight at airspeed $V_a$, altitude $h$
and flight-path angle $\gamma$ there are three unknowns,

$$
\mathbf z = (\alpha,\ \delta_e,\ \pi),
$$

with $\theta = \alpha + \gamma$, and three equations,

$$
\dot u = 0,\qquad \dot w = 0,\qquad \dot q = 0 .
$$

They are solved with a bounded least-squares method (`scipy.optimize.least_squares`)
on the full nonlinear model; the residual is below $10^{-8}$ at every point.

### Hand calculation at cruise (MTOW, 18,000 ft, 70 KCAS)

**Step 1, lift coefficient.** Level flight needs $L = W$:

$$
\bar q = \tfrac12(0.6981)(47.70)^2 = 794.3\ \text{Pa},\qquad
C_L = \frac{W}{\bar q S} = \frac{14\,362}{794.3\times27.683} = 0.653 .
$$

**Step 2, angle of attack.** Neglecting the small elevator lift,

$$
\alpha \approx \frac{C_L - C_{L_0}}{C_{L_\alpha}} = \frac{0.653 - 0.561}{6.221} = 0.0148\ \text{rad} = 0.85° .
$$

The solver gives 0.76°, because the elevator deflection adds
$C_{L_{\delta_e}}\delta_e = 0.282\times0.0366 = 0.010$ of lift.

**Step 3, elevator.** $C_m = 0$ about the CG:

$$
\delta_e = -\frac{C_{m_0} + C_{m_\alpha}\alpha}{C_{m_{\delta_e}}}
= -\frac{0.0509 - 1.1115(0.0133)}{-1.0207} = +0.0354\ \text{rad} = 2.0° .
$$

(positive = trailing edge down). The solver gives 2.10°.

**Step 4, drag and thrust.** $C_D = 0.02236$, so $D = \bar q S C_D = 491.7$ N.
Section 3.8 turns this into 39.9 hp, 35.3 % of the power available at this altitude.

| Trim point | $V_a$ [m/s] | $\alpha$ [°] | $\delta_e$ [°] | Throttle | $L/D$ | Fuel flow [kg/h] |
|---|---:|---:|---:|---:|---:|---:|
| Cruise, 18,000 ft, 70 KCAS | 47.7 | 0.76 | +2.10 | 0.353 | 29.2 | 8.14 |
| Loiter, 10,000 ft, $1.2V_s$ | 34.0 | 4.06 | −1.47 | 0.179 | 30.6 | 5.65 |
| Level at climb speed $V_y$, 300 m | 27.5 | 5.71 | −3.26 | 0.112 | 29.2 | 4.85 |
| Approach, flap 40°, −3° | 26.4 | −0.17 | +1.58 | 0.034 | 15.7 | 1.47 |

The loiter point is at 1.2 times the stall speed. The parabolic polar would put
the minimum-power speed at $C_L = \sqrt{3C_{D_0}/K} = 1.65$, above
$C_{L_{max}} = 1.43$, so the stall margin decides the loiter speed.
At 5.65 kg/h the full tank lasts 55 h at 10,000 ft.

## 4.2 Linearisation

Around a trim point $(\mathbf x_e, \mathbf u_e)$ the nonlinear model
$\dot{\mathbf x} = \mathbf f(\mathbf x, \mathbf u)$ is expanded to first order:

$$
\Delta\dot{\mathbf x} = \mathbf A\,\Delta\mathbf x + \mathbf B\,\Delta\mathbf u,\qquad
A_{ij} = \frac{\partial f_i}{\partial x_j} \approx \frac{f_i(\mathbf x_e + \varepsilon\mathbf e_j) - f_i(\mathbf x_e - \varepsilon\mathbf e_j)}{2\varepsilon}.
$$

The states are converted to Euler angles first, so the matrices use the
familiar variables: longitudinal $(u, w, q, \theta, h)$ with inputs
$(\delta_e, \pi)$, lateral $(v, p, r, \phi, \psi)$ with inputs $(\delta_a, \delta_r)$.

One detail: the $\dot\alpha$ derivatives make $\dot w$ appear on the right-hand
side ($C_{L_{\dot\alpha}}$, $C_{m_{\dot\alpha}}$). The model therefore has the form
$\mathbf E\dot{\mathbf x} = \mathbf f$, and the code solves
$\mathbf A = \mathbf E^{-1}\partial\mathbf f/\partial\mathbf x$.

## 4.3 Modes at cruise

The eigenvalues of $\mathbf A$ give the natural modes. For a complex pair
$\lambda = -\zeta\omega_n \pm j\omega_n\sqrt{1-\zeta^2}$:

$$
\omega_n = |\lambda|,\qquad \zeta = -\frac{\operatorname{Re}\lambda}{|\lambda|},\qquad T = \frac{2\pi}{|\operatorname{Im}\lambda|}.
$$

| Mode | $\omega_n$ [rad/s] | $\zeta$ | Period / time constant |
|---|---:|---:|---|
| Short period | 4.05 | 0.587 | 1.9 s |
| Phugoid | 0.249 | 0.027 | 25.2 s |
| Dutch roll | 2.01 | 0.200 | 3.2 s |
| Roll subsidence | — | — | $\tau = 0.112$ s |
| Spiral | — | — | unstable, doubles in 15.9 s |

![Pole map](../results/figures/pole_map.png)

### Hand check: phugoid (Lanchester)

The phugoid is a slow exchange of speed and height at almost constant angle of
attack. Lanchester's approximation (energy conserved, lift proportional to $V^2$):

$$
T_{ph} = \pi\sqrt2\,\frac{V}{g} = \pi\sqrt2\,\frac{47.70}{9.807} = 21.6\ \text{s},
\qquad
\zeta_{ph} = \frac{1}{\sqrt2\,(L/D)} = \frac{1}{1.414\times29.2} = 0.024 .
$$

The full model gives 25.2 s and 0.027. The 17 % longer period is expected:
Lanchester ignores the change of thrust with speed and the compressibility of
the density with height.

### Hand check: short period

Keeping only $w$ and $q$ and neglecting $Z_q$, the characteristic equation is

$$
s^2 - (Z_w + M_q + M_{\dot w}V)\,s + (Z_w M_q - M_w V) = 0 .
$$

In terms of the derivatives,
$M_\alpha = \bar qS\bar c\,C_{m_\alpha}/I_{yy} = 794.3(27.683)(1.233)(-1.1115)/2480.8 = -12.15$ s⁻²,
so the undamped frequency is at least $\sqrt{12.15} = 3.49$ rad/s;
the $Z_\alpha M_q$ product adds the rest and the model gives 4.05 rad/s.
The damping of 0.59 is in the "level 1" band of MIL-F-8785C (0.35–1.30).

### Spiral mode

The spiral mode is unstable: a small bank angle grows by a factor of two in
15.9 s if nothing holds it. The wing has no dihedral, so the roll moment due to
sideslip is weak ($C_{l_\beta} = -0.046$), while the large fin gives a strong
directional stability ($C_{n_\beta} = 0.078$). The classic stability condition
for the spiral is

$$
C_{l_\beta}C_{n_r} - C_{n_\beta}C_{l_r} > 0,
$$

and here $(-0.046)(-0.039) - (0.078)(0.167) = 0.0018 - 0.0130 = -0.0112 < 0$.
A time to double of 16 s is slow, and the roll loop of the autopilot holds it
easily. For a piloted class I aircraft in cruise, MIL-F-8785C asks for at
least 20 s for level 1 and 8 s for level 2, so this is level 2 handling.
Dihedral raises $|C_{l_\beta}|$ and is the usual way to slow or remove the
divergence; with $C_{n_r}$ as small as $-0.039$ it would take a lot of it, so
leaving the job to the autopilot is the sensible choice.
