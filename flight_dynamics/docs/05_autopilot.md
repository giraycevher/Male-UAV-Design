# 5. Autopilot

Code: [`male_uav/autopilot.py`](../male_uav/autopilot.py)
Data: [`results/autopilot_gains.json`](../results/autopilot_gains.json)

The autopilot uses successive loop closure (Beard & McLain, *Small Unmanned
Aircraft*, Ch. 6): each inner loop is closed first and treated as a fast,
ideal actuator by the loop around it. Every gain follows from a second-order
transfer function and a chosen natural frequency $\omega_n$ and damping $\zeta$,
so nothing is hand-tuned except those choices.

```
course χ ──► PI ──► φ_c ──► PD ──► δa          yaw rate r ──► washout + P ──► δr
altitude h ─► PI ──► θ_c ──► PD ──► δe
airspeed V ─► PI ──► throttle                  (cruise, loiter, approach)
airspeed V ─► PI ──► θ_c                       (climb and descent, throttle fixed)
```

All numbers below are at the design point: cruise at 18,000 ft, 70 KCAS,
$V_a = 47.70$ m/s, $\bar q = 794.3$ Pa.

## 5.1 Roll attitude loop ($\phi \to \delta_a$)

**Step 1, plant.** Keep only the roll damping and the aileron power in the
roll equation:

$$
\dot p = -a_{\phi_1}\,p + a_{\phi_2}\,\delta_a,\qquad \dot\phi \approx p
\quad\Rightarrow\quad
\frac{\phi(s)}{\delta_a(s)} = \frac{a_{\phi_2}}{s\,(s + a_{\phi_1})}.
$$

With $\Gamma = I_{xx}I_{zz} - I_{xz}^2$, $\Gamma_3 = I_{zz}/\Gamma$, $\Gamma_4 = I_{xz}/\Gamma$ and
$C_{p_p} = \Gamma_3 C_{l_p} + \Gamma_4 C_{n_p}$, $C_{p_{\delta_a}} = \Gamma_3 C_{l_{\delta_a}} + \Gamma_4 C_{n_{\delta_a}}$:

$$
a_{\phi_1} = -\bar q S b\,C_{p_p}\frac{b}{2V_a} = 9.15\ \text{s}^{-1},\qquad
a_{\phi_2} = \bar q S b\,C_{p_{\delta_a}} = 15.13\ \text{s}^{-2}.
$$

**Step 2, closed loop.** With $\delta_a = k_p(\phi_c - \phi) - k_d\,p$:

$$
\frac{\phi}{\phi_c} = \frac{a_{\phi_2}k_p}{s^2 + (a_{\phi_1} + a_{\phi_2}k_d)s + a_{\phi_2}k_p}.
$$

**Step 3, match to** $s^2 + 2\zeta\omega_n s + \omega_n^2$ **with** $\omega_n = 5$ rad/s, $\zeta = 0.9$:

$$
k_{p_\phi} = \frac{\omega_n^2}{a_{\phi_2}} = \frac{25}{15.13} = 1.652,\qquad
k_{d_\phi} = \frac{2\zeta\omega_n - a_{\phi_1}}{a_{\phi_2}} = \frac{9.0 - 9.15}{15.13} < 0 \;\Rightarrow\; 0 .
$$

The long, high-aspect-ratio wing is so well damped in roll that no rate
feedback is needed. A small integrator ($k_i = 0.05k_p$) removes the
steady-state error caused by the unstable spiral mode.

**Check.** A 20° bank command needs $\delta_a = 1.652 \times 0.349 = 0.577$ rad, which is
above the 25° limit, so the aileron saturates for the first fraction of a
second; this is visible in the step response below.

## 5.2 Course loop ($\chi \to \phi_c$)

In a coordinated turn $\dot\chi = (g/V_g)\tan\phi \approx (g/V_g)\phi$. With the roll
loop treated as ideal, a PI controller gives

$$
\frac{\chi}{\chi_c} = \frac{2\zeta\omega_n s + \omega_n^2}{s^2 + 2\zeta\omega_n s + \omega_n^2},\qquad
k_{p_\chi} = \frac{2\zeta\omega_n V_g}{g},\quad k_{i_\chi} = \frac{\omega_n^2 V_g}{g}.
$$

The course loop must be about 10 times slower than the roll loop:
$\omega_{n_\chi} = 5/10 = 0.5$ rad/s, $\zeta = 0.85$:

$$
k_{p_\chi} = \frac{2(0.85)(0.5)(47.70)}{9.807} = 4.13,\qquad
k_{i_\chi} = \frac{(0.5)^2(47.70)}{9.807} = 1.22 .
$$

The bank command is limited to 25° (30° in the climb orbit).

## 5.3 Yaw damper ($r \to \delta_r$)

The Dutch roll has only $\zeta = 0.20$. A washout filter passes yaw rate
oscillations but not the steady yaw rate of a turn:

$$
r_{hp}(s) = \frac{\tau s}{\tau s + 1}\,r(s),\quad \tau = 1\ \text{s},\qquad
\delta_r = k_r\,r_{hp},\quad k_r = 0.8 .
$$

$k_r$ comes from a sweep on the linear lateral model with the washout added as
a fifth state (`yaw_damper_sweep` in `results/modes.json`):

| $k_r$ | 0 | 0.4 | 0.8 | 1.2 |
|---|---:|---:|---:|---:|
| Dutch roll $\omega_n$ [rad/s] | 2.01 | 1.70 | 1.24 | 1.01 |
| Dutch roll $\zeta$ | 0.20 | 0.44 | 0.54 | 0.51 |

0.8 is close to the best damping on the root locus; beyond it the damping
falls again. Because $C_{n_{\delta_r}} < 0$ (trailing edge left yaws the nose left),
damping a positive yaw rate needs a positive rudder.

## 5.4 Pitch attitude loop ($\theta \to \delta_e$)

**Plant** (short period with $\dot\theta \approx q$):

$$
\frac{\theta(s)}{\delta_e(s)} = \frac{a_{\theta_3}}{s^2 + a_{\theta_1}s + a_{\theta_2}},
$$

$$
a_{\theta_1} = -\frac{\bar qS\bar c}{I_{yy}}C_{m_q}\frac{\bar c}{2V_a} = 2.39,\quad
a_{\theta_2} = -\frac{\bar qS\bar c}{I_{yy}}C_{m_\alpha} = 12.15,\quad
a_{\theta_3} = \frac{\bar qS\bar c}{I_{yy}}C_{m_{\delta_e}} = -11.15 .
$$

**Closed loop** with $\delta_e = \delta_{e,trim} + k_p(\theta_c - \theta) - k_d\,q$:

$$
s^2 + (a_{\theta_1} + k_d a_{\theta_3})s + (a_{\theta_2} + k_p a_{\theta_3}) = 0 .
$$

**Gains** for $\omega_n = 5$ rad/s, $\zeta = 0.8$:

$$
k_{p_\theta} = \frac{\omega_n^2 - a_{\theta_2}}{a_{\theta_3}} = \frac{25 - 12.15}{-11.15} = -1.152,\qquad
k_{d_\theta} = \frac{2\zeta\omega_n - a_{\theta_1}}{a_{\theta_3}} = \frac{8 - 2.39}{-11.15} = -0.503 .
$$

The negative signs are correct: a trailing-edge-up (negative) elevator pitches
the nose up. The loop has a steady-state gain below one,

$$
K_{\theta,DC} = \frac{k_p a_{\theta_3}}{a_{\theta_2} + k_p a_{\theta_3}} = \frac{12.85}{12.15 + 12.85} = 0.514,
$$

which the outer loops take into account. A feed-forward of the trim elevator
(from a table of trim points vs. speed and flap setting) removes most of the
remaining error.

## 5.5 Altitude loop ($h \to \theta_c$)

With the pitch loop as a gain $K_{\theta,DC}$, $\dot h \approx V_a\theta$, so
$h/\theta_c = K_{\theta,DC}V_a/s$. A PI controller gives a second-order loop with

$$
k_{p_h} = \frac{2\zeta\omega_n}{K_{\theta,DC}V_a},\qquad k_{i_h} = \frac{\omega_n^2}{K_{\theta,DC}V_a}.
$$

With bandwidth separation 18 from the pitch loop, $\omega_{n_h} = 5/18 = 0.278$ rad/s, $\zeta = 0.9$:

$$
k_{p_h} = \frac{2(0.9)(0.278)}{0.514\times47.70} = 0.0204\ \text{rad/m},\qquad
k_{i_h} = \frac{0.0772}{24.52} = 0.00315\ \text{rad/(m s)} .
$$

So a 10 m altitude error commands about 0.2 rad ≈ 12° of pitch. To keep the
aircraft away from the stall after a large altitude change, the reference
altitude moves towards the target at 2 m/s and the error seen by the loop is
clipped to ±8 m.

## 5.6 Airspeed with throttle ($V_a \to \pi$)

From the linear model the speed equation is
$\dot V_a = -a_{V_1}V_a + a_{V_2}\pi$ with $a_{V_1} = 0.0172$ s⁻¹ and
$a_{V_2} = 0.908$ m/s² per unit throttle. With a PI controller:

$$
k_{p_V} = \frac{2\zeta\omega_n - a_{V_1}}{a_{V_2}},\qquad k_{i_V} = \frac{\omega_n^2}{a_{V_2}} .
$$

With $\omega_n = 0.12$ rad/s, $\zeta = 1$: $k_{p_V} = (0.24 - 0.017)/0.908 = 0.245$ per m/s
and $k_{i_V} = 0.0144/0.908 = 0.0159$.

The bandwidth is deliberately low. The first design used 0.35 rad/s, and in
turbulence the throttle swung from idle to full every ten seconds. At 0.12 rad/s
the throttle follows only the slow part of the gusts. The loop also sees
airspeed through a 2 s low-pass filter, and the trim throttle is fed forward.

## 5.7 Airspeed with pitch ($V_a \to \theta_c$)

In the climb the throttle is at full power, and in the descent it is at idle,
so airspeed is held with pitch. Raising the nose by $\Delta\theta$ trades speed:
$\dot V_a \approx -g\,K_{\theta,DC}\,\Delta\theta_c - a_{V_1}V_a$, giving

$$
k_{p_{V_2}} = \frac{a_{V_1} - 2\zeta\omega_n}{K_{\theta,DC}\,g},\qquad
k_{i_{V_2}} = -\frac{\omega_n^2}{K_{\theta,DC}\,g}.
$$

With $\omega_n = 5/20 = 0.25$ rad/s, $\zeta = 0.9$:
$k_{p_{V_2}} = (0.017 - 0.45)/(0.514\times9.807) = -0.0858$ rad per m/s, $k_{i_{V_2}} = -0.0124$.

This loop uses a faster 0.7 s speed filter: a longer lag combined with the
phugoid made it cycle between −15° and +6° of pitch in the descent.

## 5.8 Gain scheduling

The inner-loop gains ($\phi$, $\theta$, yaw damper) scale with dynamic pressure,
because control power does:

$$
k(\bar q) = k_{design}\,\frac{\bar q_{design}}{\bar q},\qquad 0.5 \le \frac{\bar q_{design}}{\bar q} \le 3 .
$$

**Example, approach at 26 m/s EAS:** $\bar q = \tfrac12(1.225)(26)^2 = 414$ Pa, so the gains are
$794.3/414 = 1.92$ times the cruise values.

## 5.9 Anti-windup and mode switches

Every PI loop has output limits. Its integrator runs only while the output is
inside the limits, or when integration would pull it back inside. The
condition uses the sign of $k_i\,e$, because some loops ($k_{i_{V_2}}$) have a
negative integral gain. When the mission switches mode, the integrator is
preloaded so that the output does not jump (bumpless transfer):

$$
i_0 = \frac{u_{now} - u_{ff}}{k_i}.
$$

## 5.10 Step responses on the nonlinear model

![Autopilot step responses](../results/figures/autopilot_steps.png)

| Step | Result |
|---|---|
| Bank 0 → 20° | reached in about 1.5 s, 1° overshoot, peak sideslip 6° |
| Altitude +50 m | reached in about 12 s, 3 m overshoot |
| Airspeed +3 m/s | reached in about 12 s, settles in about 30 s, 0.4 m/s overshoot |

These are on the full nonlinear 6-DoF model, not the linear design model, so
they also check that the simplifications of the design hold.
