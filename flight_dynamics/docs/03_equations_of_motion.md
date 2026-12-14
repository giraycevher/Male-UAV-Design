# 3. Equations of motion, engine, atmosphere and wind

Code: [`male_uav/dynamics.py`](../male_uav/dynamics.py),
[`male_uav/propulsion.py`](../male_uav/propulsion.py),
[`male_uav/atmosphere.py`](../male_uav/atmosphere.py)

## 3.1 State vector

The aircraft is a rigid body over a flat, non-rotating Earth. The state has 19
elements:

| Index | State | Meaning |
|---|---|---|
| 0–2 | $p_n, p_e, p_d$ | position in NED [m] |
| 3–5 | $u, v, w$ | velocity relative to the ground, body axes [m/s] |
| 6–9 | $q_0 \dots q_3$ | attitude quaternion (body → NED) |
| 10–12 | $p, q, r$ | body rates [rad/s] |
| 13–15 | $\delta_e, \delta_a, \delta_r$ | control-surface positions [rad] |
| 16 | $\pi$ | engine power fraction |
| 17 | $\alpha_f$ | filtered angle of attack (for $\dot\alpha$) |
| 18 | $m_f$ | fuel burnt [kg] |

## 3.2 Translational dynamics

Newton's second law in a rotating (body) frame. Start from the inertial
derivative of the velocity vector $\mathbf V$:

$$
\left.\frac{d\mathbf V}{dt}\right|_{inertial} = \left.\frac{d\mathbf V}{dt}\right|_{body} + \boldsymbol\omega\times\mathbf V .
$$

Multiplying by the mass and setting it equal to the sum of the forces gives

$$
\dot{\mathbf V} = \frac{\mathbf F_{aero} + \mathbf F_{thrust} + \mathbf F_{gear}}{m} + \mathbf R^T\begin{bmatrix}0\\0\\g\end{bmatrix} - \boldsymbol\omega\times\mathbf V ,
$$

where $\mathbf R$ is the body-to-NED rotation matrix. Written out:

$$
\begin{aligned}
\dot u &= rv - qw + F_x/m - g\sin\theta\\
\dot v &= pw - ru + F_y/m + g\cos\theta\sin\phi\\
\dot w &= qu - pv + F_z/m + g\cos\theta\cos\phi
\end{aligned}
$$

The mass decreases as fuel burns: $m = m_0 - m_f$.

**Numeric example (steady cruise).** At trim $\boldsymbol\omega = 0$,
$\phi = 0$, $\theta = \alpha = 0.76°$. The $\dot u$ equation must be zero:

$$
F_x/m = g\sin\theta \;\Rightarrow\; F_x = 14\,362\sin(0.76°) = 190.5\ \text{N}.
$$

$F_x$ is thrust minus the body-axis drag component. With $T = 491.8$ N and
$\bar q S = 794.3\times 27.683 = 21\,989$ N:
$X_{aero} = 21\,989(-0.02236\cos 0.76° + 0.6529\sin 0.76°) = -301.3$ N, and
$491.8 - 301.3 = 190.5$ N. The balance closes.

## 3.3 Rotational dynamics

Euler's equation for a rigid body with inertia tensor $\mathbf J$:

$$
\mathbf J\dot{\boldsymbol\omega} + \boldsymbol\omega\times\mathbf J\boldsymbol\omega = \mathbf M
\quad\Rightarrow\quad
\dot{\boldsymbol\omega} = \mathbf J^{-1}\left(\mathbf M - \boldsymbol\omega\times\mathbf J\boldsymbol\omega\right).
$$

With the aircraft symmetric about its $xz$ plane only $I_{xz}$ is non-zero
off the diagonal, so roll and yaw are coupled:

$$
\mathbf J = \begin{bmatrix} I_{xx} & 0 & -I_{xz}\\ 0 & I_{yy} & 0\\ -I_{xz} & 0 & I_{zz}\end{bmatrix}
= \begin{bmatrix} 9290.5 & 0 & -434.5\\ 0 & 2480.8 & 0\\ -434.5 & 0 & 11129.5\end{bmatrix}\ \text{kg m}^2 .
$$

**Numeric example.** An aileron step of $\delta_a = 5°$ at cruise gives
$L = \bar q S b\,C_{l_{\delta_a}}\delta_a = 21\,989 \times 23.53 \times 0.2714 \times 0.0873 = 12\,260$ N·m.
Ignoring the small $I_{xz}$ coupling, the initial roll acceleration is
$\dot p = 12\,260 / 9290.5 = 1.32$ rad/s² = 76 °/s².

The moment from the engine: the thrust line is on the fuselage axis, $z_{cg} = 0.073$ m
above it, so $M_T = z_T\,T$ adds a small nose-up moment with power.

## 3.4 Attitude: quaternions

Euler angles have a singularity at $\theta = \pm 90°$. Quaternions do not, so the
attitude is integrated as

$$
\dot{\mathbf q} = \tfrac12\,\mathbf q\otimes\begin{bmatrix}0\\ \boldsymbol\omega\end{bmatrix}
= \frac12\begin{bmatrix}
-q_1 p - q_2 q - q_3 r\\
q_0 p + q_2 r - q_3 q\\
q_0 q - q_1 r + q_3 p\\
q_0 r + q_1 q - q_2 p
\end{bmatrix} + \lambda\,\mathbf q,
\qquad \lambda = 1 - |\mathbf q|^2 .
$$

The $\lambda\mathbf q$ term pulls the norm back to 1, and the quaternion is also
normalised after each step. Position follows from $\dot{\mathbf p} = \mathbf R\,\mathbf V$.

## 3.5 Air-relative velocity, $\alpha$, $\beta$

The aerodynamic forces depend on the velocity relative to the air, not to the
ground. With the steady wind $\mathbf w_{ned}$ and the body-axis gust $\mathbf g_b$:

$$
\mathbf V_r = \mathbf V - \mathbf R^T\mathbf w_{ned} - \mathbf g_b,\qquad
V_a = |\mathbf V_r|,\qquad
\alpha = \operatorname{atan2}(w_r, u_r),\qquad
\beta = \arcsin(v_r / V_a).
$$

$\dot\alpha$ comes from a first-order filter with $\tau = 0.05$ s, which avoids an
algebraic loop: $\dot\alpha = (\alpha - \alpha_f)/\tau$.

## 3.6 Actuators

Each control surface is a first-order servo with a 0.05 s time constant and a
60 °/s rate limit; the engine has a 0.8 s lag:

$$
\dot\delta = \operatorname{clip}\left(\frac{\delta_c - \delta}{\tau},\ -60°/\text{s},\ +60°/\text{s}\right),
\qquad
\dot\pi = \frac{\pi_c - \pi}{0.8} .
$$

Limits from the report: elevator +15° / −25° (trailing edge down / up), aileron
and rudder ±25°, flap 0 / 15 / 40°.

## 3.7 Atmosphere

International Standard Atmosphere, troposphere:

$$
T = T_0 - Lh,\qquad
p = p_0\left(\frac{T}{T_0}\right)^{g_0/(RL)},\qquad
\rho = \frac{p}{RT},
$$

with $T_0 = 288.15$ K, $L = 0.0065$ K/m, $p_0 = 101\,325$ Pa, $R = 287.05$ J/(kg K).

**Numeric example, 18,000 ft = 5486.4 m.**

$$
T = 288.15 - 0.0065(5486.4) = 252.49\ \text{K},\qquad
\frac{g_0}{RL} = \frac{9.80665}{287.05\times 0.0065} = 5.2559,
$$

$$
p = 101\,325\left(\frac{252.49}{288.15}\right)^{5.2559} = 50\,600\ \text{Pa},\qquad
\rho = \frac{50\,600}{287.05\times 252.49} = 0.6981\ \text{kg/m}^3 .
$$

The density ratio is $\sigma = 0.6981/1.225 = 0.570$, so 70 KCAS (36.0 m/s
equivalent airspeed) is $36.0/\sqrt{0.570} = 47.7$ m/s true airspeed (92.7 kt).

## 3.8 Engine and propeller

**Power lapse** (Gagg & Farrar, report Section 12.2), rated 220 hp:

$$
P_{avail}(h) = P_{SL}\,(1.132\,\sigma - 0.132).
$$

At 18,000 ft: $P_{avail} = 220(1.132\times0.570 - 0.132) = 112.9$ hp.

**Thrust from momentum theory.** The propeller disk ($D = 1.90$ m,
$A = \pi D^2/4 = 2.835$ m²) accelerates the air through it by an induced
velocity $v_i$. Momentum and energy give

$$
T = 2\rho A\,v_i\,(V + v_i),\qquad
\eta_{prof}\,P = T\,(V + v_i).
$$

The profile efficiency $\eta_{prof} = 0.83$ accounts for blade drag and swirl.
Eliminating $T$ gives one equation in $v_i$, solved by Newton's method:

$$
f(v_i) = 2\rho A\,v_i(V + v_i)^2 - \eta_{prof}P = 0 .
$$

**Numeric example (cruise).** $P = 39.87$ hp = 29.73 kW, $V = 47.70$ m/s,
$\rho = 0.698$:
$\eta_{prof}P = 24\,675$ W and $2\rho A = 3.958$ kg/m. Newton converges to
$v_i = 2.476$ m/s, so

$$
T = 3.958 \times 2.476 \times 50.18 = 491.8\ \text{N},\qquad
\eta = \frac{TV}{P} = \frac{491.8\times47.70}{29\,730} = 0.789 .
$$

The report assumes $\eta = 0.80$ at cruise; the model lands within 1.5 %.

**Fuel flow** with the report BSFC of 0.45 lb/(hp·h):
$\dot m_f = 0.45\times0.4536\times39.87 = 8.14$ kg/h. With 311.84 kg of fuel this
is 38 h at MTOW cruise, above the 24 h requirement (the real endurance is
longer, because the aircraft gets lighter).

## 3.9 Landing gear and ground contact

For each wheel the contact point $\mathbf p_c = \mathbf p + \mathbf R\,\mathbf r_b$ is
checked against the ground plane. When it is below the ground by $\delta$:

$$
N = k\,\delta\,\tfrac12\left(1 + (\delta/\delta_s)^2\right) + c\,\dot\delta,\qquad
\mathbf F = -\mu N\tanh\!\left(\frac{v_l}{0.3}\right)\hat{\mathbf x}_h
- \mu_s N\tanh\!\left(\frac{v_t}{0.15}\right)\hat{\mathbf y}_h - N\hat{\mathbf z}.
$$

$\mu = 0.025$ rolling, $+0.40\times$brake on the main wheels, $\mu_s = 0.70$
side friction. The $\tanh$ replaces the discontinuous Coulomb friction so the
integrator does not chatter. The nose wheel steers. A tail bumper at the
fuselage tail prevents a tail strike.

## 3.10 Wind and turbulence

A steady 6 m/s wind from 270° blows above 1500 m and fades to zero at 300 m,
so take-off and landing are flown in calm air. Turbulence follows the
MIL-F-8785C Dryden spectra with $\sigma = 0.8$ m/s ("light") and $L = 533$ m
above 1000 ft:

$$
H_u(s) = \sigma_u\sqrt{\frac{2L_u}{\pi V}}\frac{1}{1 + \frac{L_u}{V}s},
\qquad
H_w(s) = \sigma_w\sqrt{\frac{L_w}{\pi V}}\frac{1 + \sqrt3\frac{L_w}{V}s}{\left(1 + \frac{L_w}{V}s\right)^2},
$$

driven by white noise. Below 1000 ft the low-altitude length scales and
intensities of the same standard are used.

## 3.11 Integration

Classical fourth-order Runge–Kutta, $\Delta t = 0.02$ s in the air and
0.005 s near the ground (stiff gear springs). A 105-minute mission takes about
three minutes on one CPU core.
