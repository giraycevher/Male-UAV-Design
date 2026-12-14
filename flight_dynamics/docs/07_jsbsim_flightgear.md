# 7. JSBSim flight model and the FlightGear mission

Code: [`scripts/build_jsbsim_model.py`](../scripts/build_jsbsim_model.py),
[`male_uav/jsbsim_plant.py`](../male_uav/jsbsim_plant.py),
[`scripts/compare_jsbsim.py`](../scripts/compare_jsbsim.py),
[`male_uav/visual_model.py`](../male_uav/visual_model.py),
[`scripts/build_flightgear_model.py`](../scripts/build_flightgear_model.py),
[`scripts/render_flightgear.py`](../scripts/render_flightgear.py)
Aircraft package: [`flightgear/MaleUAV/`](../flightgear/MaleUAV)
Data: [`results/jsbsim/compare.json`](../results/jsbsim/compare.json)

The aircraft of Chapters 1 to 6 is written as a JSBSim flight model. JSBSim
is the flight dynamics engine of FlightGear and is used in industry and
research, so it serves two purposes here:

1. **An independent check.** JSBSim has its own equations of motion (WGS-84
   rotating Earth, US 1976 atmosphere, its own integrator and landing gear).
   Only the aircraft data is shared. If trims, modes and the full mission agree,
   the Python equations of motion and integration are right.
2. **A real flight simulator.** The same file flies in FlightGear, with real
   scenery, and the mission video is recorded there.

## 7.1 What goes into the JSBSim file

Every number in `flightgear/MaleUAV/MaleUAV.xml` is generated from the
Python model by `build_jsbsim_model.py`; nothing is typed by hand.

| XML section | Source in the Python model |
|---|---|
| `metrics` | $S = 27.683$ m², $b = 23.53$ m, $\bar c = 1.233$ m, aero reference point at the CG |
| `mass_balance` | empty mass, empty CG and empty inertia from `aircraft.mass_items` |
| `propulsion/tank` | fuel mass 311.84 kg at the fuel CG |
| `ground_reactions` | gear positions, stiffness, damping and friction of `dynamics.Plant` |
| `aerodynamics` | $C_L, C_D, C_m(\alpha, \delta_f)$ tables and the derivatives of Chapter 2 |
| `system` | actuators, flaps, engine lapse, propeller and fuel burn of Chapter 3 |

### Frames and units

JSBSim places parts in a **structural frame**: $x$ from the nose to the tail,
$y$ to the right, $z$ up. The report's station coordinates use the same
frame, so positions are copied directly. The equations of motion run in the
usual body frame (FRD: $x$ forward, $y$ right, $z$ down). A point at station
$\mathbf r_s$ is at

$$
\mathbf r_b = \begin{bmatrix} -(x_s - x_{cg}) \\ y_s - y_{cg} \\ -(z_s - z_{cg}) \end{bmatrix}
$$

from the CG in body axes.

**Example, nose wheel.** Nose wheel at $(1.25, 0, -1.23)$ m, CG at
$(2.091, 0, 0.0726)$ m:

$$
\mathbf r_b = (-(1.25 - 2.091),\ 0,\ -(-1.23 - 0.0726)) = (0.841,\ 0,\ 1.303)\ \text{m},
$$

0.84 m ahead of the CG and 1.30 m below it.

### Mass and inertia

JSBSim adds the fuel tank as a point mass. So the file holds the **empty**
aircraft, and JSBSim recombines it with the fuel.

**Step 1, CG.** Empty mass 1152.66 kg with its CG at $z = 0.0788$ m; fuel
311.84 kg at $z = 0.050$ m:

$$
z_{cg} = \frac{1152.66\times0.0788 + 311.84\times0.050}{1152.66 + 311.84}
= \frac{90.83 + 15.59}{1464.50} = 0.0727\ \text{m},
$$

which is the full-fuel CG of Chapter 1 (0.0726 m).

**Step 2, units.** JSBSim wants inertia in slug·ft². With 1 slug = 14.5939 kg
and 1 ft = 0.3048 m,

$$
1\ \text{slug·ft}^2 = 14.5939\times0.3048^2 = 1.35582\ \text{kg·m}^2 .
$$

The empty roll inertia $I_{xx} = 9254.1$ kg·m² is written as
$9254.1/1.35582 = 6825.5$ slug·ft².

**Step 3, sign of $I_{xz}$.** JSBSim reads `<ixz>` as the off-diagonal term of
the inertia matrix, $-\int xz\,dm$. The Python tensor stores the same term, so
$-434.5$ kg·m² is written as $-434.5/1.35582 = -320.5$ slug·ft².

## 7.2 Aerodynamics in body axes

JSBSim sums forces and moments per axis. The Python model works with lift and
drag in wind axes, and the lateral derivatives in stability axes. Each
coefficient is written as a JSBSim function and then rotated into body axes.

**Longitudinal.** Lift is perpendicular to the airflow and drag is along it.
Rotated by $\alpha$ into body axes:

$$
X = \bar q S\,(C_L\sin\alpha - C_D\cos\alpha),\qquad
Z = -\bar q S\,(C_L\cos\alpha + C_D\sin\alpha),\qquad
M = \bar q S \bar c\, C_m .
$$

$C_L$, $C_D$ and $C_m$ are 2D tables over $\alpha$ and flap deflection
(0° to 40° in 5° steps), sampled from `aerodynamics.Aerodynamics` (VLM
derivatives, the report's drag polar and the stall blend). The pitch-rate,
$\dot\alpha$ and elevator terms are added as linear functions, exactly as in
Chapter 2. Drag also gets the gear, sideslip and control-surface terms of
Chapter 2.

**Lateral.** $C_l$ and $C_n$ are built in stability axes,

$$
C_{l,s} = C_{l_\beta}\beta + C_{l_p}\frac{pb}{2V} + C_{l_r}\frac{rb}{2V} + C_{l_{\delta_a}}\delta_a + C_{l_{\delta_r}}\delta_r ,
$$

and the same for $C_{n,s}$. They are rotated to body axes:

$$
L = \bar q S b\,(C_{l,s}\cos\alpha - C_{n,s}\sin\alpha),\qquad
N = \bar q S b\,(C_{l,s}\sin\alpha + C_{n,s}\cos\alpha).
$$

**Example, cruise.** At 18,000 ft and 70 KCAS: $\rho = 0.69814$ kg/m³ and
$V = 47.707$ m/s. Then

$$
\bar q = \tfrac12(0.69814)(47.707)^2 = 794.5\ \text{Pa} = 16.59\ \text{lbf/ft}^2 .
$$

JSBSim reports 16.60 psf. At trim, $\alpha = 0.756°$, $C_L = 0.6523$ and
$C_D = 0.02237$. That gives

$$
Z = -794.5\times27.683\,(0.6523\cos0.756° + 0.02237\sin0.756°)
= -21\,995\times0.6525 = -14\,352\ \text{N} = -3227\ \text{lbf},
$$

the weight of the aircraft (14,362 N) less the small upward thrust and
elevator components. JSBSim prints $-3227.9$ lbf.

## 7.3 Propeller and engine

JSBSim's own propeller model needs blade tables that the report does not have.
So the actuator disk of Chapter 3 is written as JSBSim functions, and the
thrust is applied through an `external_reactions` force at the propeller hub.

**Engine.** Rated shaft power $P_r = 164.05$ kW (220 hp), with the
Gagg-Farrar lapse

$$
P = \pi\,P_r\,(1.132\,\sigma - 0.132),\qquad \sigma = \rho/\rho_0 .
$$

**Propeller.** For the disk area $A$ and profile efficiency $\eta = 0.83$, the
momentum equation for the induced velocity $v$ is

$$
\eta P = T(V + v),\qquad T = 2\rho A v (V + v)
\;\Rightarrow\; 2\rho A\, v (V + v)^2 = \eta P .
$$

A cubic cannot be solved inside a JSBSim function, but it can be made
dimensionless. Divide by $2\rho A v_0^3$, with

$$
v_0 = \left(\frac{\eta P}{2\rho A}\right)^{1/3},\qquad u = \frac{V}{v_0},\qquad w = \frac{v}{v_0}.
$$

Then the equation becomes $w(u + w)^2 = 1$, which depends on $u$ only. Its
root $w(u)$ is solved once in Python, and the table

$$
g(u) = w(u + w) = \frac{1}{u + w}
$$

is written into the XML. The thrust is

$$
T = 2\rho A v_0^2\, w(u + w) = \frac{\eta P}{v_0}\, g(u).
$$

**Example, cruise.** $P = 29.66$ kW, $\rho = 0.69814$ kg/m³, $A = \pi(1.9)^2/4 = 2.835$ m²:

$$
v_0 = \left(\frac{0.83\times29\,660}{2\times0.69814\times2.835}\right)^{1/3} = (6218)^{1/3} = 18.39\ \text{m/s},
$$

$$
u = 47.707/18.39 = 2.594,\qquad w(u + w)^2 = 1 \Rightarrow w = 0.134,\qquad g = \frac{1}{2.728} = 0.3665,
$$

$$
T = \frac{0.83\times29\,660}{18.39}\times0.3665 = 1338.7\times0.3665 = 491\ \text{N}.
$$

JSBSim gives 492.4 N and the Python model 491.8 N (the hand numbers are rounded).

**Fuel.** Fuel flow is $\dot m_f = \text{BSFC}\cdot P$ with
BSFC $= 0.45$ lb/(hp·h) $= 7.603\times10^{-8}$ kg/J:

$$
\dot m_f = 7.603\times10^{-8}\times29\,660 = 2.255\times10^{-3}\ \text{kg/s} = 8.12\ \text{kg/h}.
$$

An FCS `integrator` adds it up, and the tank contents are set from it, so the
mass and CG change as fuel burns.

**A pitfall: the time step.** JSBSim's FCS components read the time step when
the aircraft is loaded. If `set_dt` is called after `load_model`, the
integrators and actuator lags keep the default $1/120$ s while the equations of
motion run at 0.005 s. Every integrator then runs
$(1/120)/0.005 = 1.667$ times too fast. In the first runs the mission burned
30 kg instead of 18 kg. The fix is to set the time step first
(`jsbsim_plant.new_fdm`).

## 7.4 Landing gear

Each wheel is a JSBSim `BOGEY` contact with the spring and damper of
Chapter 3: nose $k = 57\,163$ N/m, $c = 4898$ N·s/m; each main gear
$k = 115\,037$ N/m, $c = 9857$ N·s/m. The brakes act on the main wheels and the
nose wheel steers up to 30°.

**Static check.** On the ground the weight is shared by the main and nose
wheels in the ratio of their distances from the CG (0.84 m to the nose,
0.21 m to the mains):

$$
F_{nose} = 14\,362\times\frac{0.209}{0.841 + 0.209} = 2859\ \text{N},\qquad
\delta_{nose} = \frac{2859}{57\,163} = 5.0\ \text{cm},
$$

$$
F_{main} = \frac{14\,362 - 2859}{2} = 5752\ \text{N},\qquad
\delta_{main} = \frac{5752}{115\,037} = 5.0\ \text{cm}.
$$

Both compress by the same 5 cm, so the aircraft sits level, as in the Python
model.

## 7.5 Trim in JSBSim

JSBSim's own trim routine sets the controls by its own rules. To compare like
with like, `jsbsim_plant.trim_level` solves the same problem as Chapter 4:
unknowns $(\alpha, \delta_e, \pi)$, residuals $(\dot u, \dot w, \dot q)$, with a
bounded least-squares solver. Each evaluation sets the initial conditions and
calls `run_ic` twice. The second call makes $\dot\alpha$ consistent with the
accelerations of the first.

| Case | α (Python / JSBSim) | δe | Throttle |
|---|---|---|---|
| Cruise, 18,000 ft, 70 KCAS | 0.76° / 0.76° | 2.10° / 2.11° | 0.353 / 0.352 |
| Loiter, 10,000 ft, 34 m/s | 4.09° / 4.09° | −1.49° / −1.50° | 0.179 / 0.177 |
| Climb, 1500 m, 30 m/s, +5° | 4.93° / 4.95° | −2.10° / −2.11° | 0.564 / 0.565 |
| Descent, 3000 m, 42 m/s, −4°, flaps 15° | −3.99° / −3.99° | 6.16° / 6.16° | 0.023 / 0.025 |
| Approach, 300 m, 26 m/s, −3°, flaps 40°, gear down | 0.19° / 0.21° | 1.19° / 1.17° | 0.032 / 0.032 |

All angles agree within 0.02°, and the throttle within 0.002. (In the descent
case the throttle is at its idle stop, so neither model reaches an exact trim.)

## 7.6 Dynamic modes from a free flight

JSBSim does not give a state matrix. So the modes of both models are measured
in the same way, from a flight with the controls held fixed.

**Step 1, excite.** Start from trim, add a small disturbance ($\Delta w$ and
$\Delta q$ for the longitudinal modes, $\Delta v$ and $\Delta p$ for the lateral
ones) and record the state every $\Delta t = 0.1$ s.

**Step 2, fit a linear map.** Near trim the response obeys
$\mathbf x_{k+1} = F\,\mathbf x_k$. Stack the samples as
$X = [\mathbf x_0 \dots \mathbf x_{N-1}]$ and $X' = [\mathbf x_1 \dots \mathbf x_N]$ and solve
$F = X' X^{+}$ by least squares.

**Step 3, eigenvalues.** If $\mathbf x(t) = e^{\lambda t}\mathbf x_0$, one sample
later $\mathbf x_{k+1} = e^{\lambda\Delta t}\mathbf x_k$. So each eigenvalue $\mu$
of $F$ gives

$$
\lambda = \frac{\ln \mu}{\Delta t},\qquad \omega_n = |\lambda|,\qquad \zeta = -\frac{\operatorname{Re}\lambda}{|\lambda|}.
$$

**Example, phugoid in JSBSim.** The fit gives
$\mu = 0.99929\, e^{\pm i\,0.024934}$. Then

$$
\lambda = \frac{\ln 0.99929 \pm i\,0.024934}{0.1} = -0.00711 \pm 0.24934\,i\ \text{s}^{-1},
$$

$$
\omega_n = 0.2494\ \text{rad/s},\qquad \zeta = \frac{0.00711}{0.2494} = 0.0285,\qquad
T = \frac{2\pi}{0.24934} = 25.2\ \text{s}.
$$

| Mode | Python (fit) | JSBSim (fit) | Python (linearised, Ch. 4) |
|---|---|---|---|
| Short period ωn, ζ | 4.37 rad/s, 0.56 | 4.08 rad/s, 0.58 | 4.05 rad/s, 0.59 |
| Phugoid T, ζ | 25.2 s, 0.029 | 25.2 s, 0.029 | 25.2 s, 0.028 |
| Roll time constant | 0.112 s | 0.109 s | 0.112 s |
| Dutch roll ωn, ζ | 2.01 rad/s, 0.20 | 2.02 rad/s, 0.20 | 2.01 rad/s, 0.20 |
| Spiral, time to double | 15.9 s | 15.3 s | 15.9 s |

The short period is only 4 samples per period at 0.1 s, so its fitted value is
the least precise. The JSBSim fit is close to the linearised value.

The longitudinal fit uses the first 90 s. Over longer runs the rotating Earth of
JSBSim slowly starts the unstable spiral mode, which then mixes into the
longitudinal response.

## 7.7 The full mission in JSBSim

`JSBSimPlant` replaces the Python plant behind the same interface. The same
autopilot, guidance and mission logic of Chapters 5 and 6 then fly the whole
mission in JSBSim. Python works in a flat north-east-down frame, so each
JSBSim position is mapped back to that frame around the runway threshold
(Section 7.9).

```bash
python scripts/compare_jsbsim.py      # trims, modes and the full mission in both models
```

| | Python | JSBSim |
|---|---|---|
| Flight time (to 3 s after the stop) | 6250.5 s | 6259.9 s |
| Fuel burned | 18.01 kg | 18.02 kg |
| Touch-down sink rate | 0.25 m/s | 0.26 m/s |
| Touch-down point (past threshold) | 361.1 m | 361.7 m |
| Stop point (past threshold) | 664.0 m | 663.1 m |
| Distance from the centre line at stop | 0.00 m | 0.01 m |

![JSBSim vs Python](../results/figures/jsbsim_vs_python.png)

The two models agree within the effect of the turbulence over the whole flight.

**A bug the comparison found.** In the first JSBSim runs the aircraft swerved
up to 26° on the landing roll and stopped 3.5 m off the centre line, while the
Python model rolled straight. The cause was a sign error in the rudder part of
the ground steering law in `mission.py`. A positive rudder deflection yaws the
nose to the left ($C_{n_{\delta_r}} = -0.065 < 0$), so to turn back from a
heading error $e_\psi > 0$ the rudder must be positive:

$$
\delta_r = 0.06\,e_y + 3.0\,e_\psi + 1.5\,r .
$$

The old law had all three signs reversed, so the rudder pushed the nose further
off. In the Python model the tyres' side friction is stiff enough to hold the
aircraft straight through the nose-wheel steering alone, which hid the error.
JSBSim's tyre model lets the wheels slip sideways, so the wrong rudder won. With
the sign corrected both models roll out straight; the largest heading error on
the JSBSim landing roll is 0.17°.

## 7.8 The FlightGear aircraft

`build_flightgear_model.py` writes the rest of the FlightGear package:

```
flightgear/MaleUAV/
├── MaleUAV-set.xml        # aircraft definition for FlightGear
├── MaleUAV.xml            # JSBSim flight model (Section 7.1)
├── Systems/controls.xml   # throttle lever -> JSBSim throttle
└── Models/
    ├── MaleUAV.ac         # 3D model (AC3D, 34 parts, 19,548 triangles)
    └── MaleUAV.xml        # animations: surfaces, flaps, gear, propeller
```

**3D model.** `visual_model.py` builds the airframe from the same numbers as
the flight model: NACA 4415 wing sections lofted from root to tip, NACA 0009
tails, the fuselage through the OpenVSP stations, the EO/IR ball, the satcom
fairing, the propeller and the tricycle gear. Each control surface is a
separate part with its hinge line.

**Axes.** A FlightGear model uses $x$ aft, $y$ right, $z$ up, and FlightGear
reads an AC3D file with $y$ up. So each point is written as
$(x, y, z)_{AC} = (x, z, -y)_{FG}$. A wing-tip point at $(2.1, 11.77, 0.3)$ m in
the model frame is written as $(2.1, 0.3, -11.77)$ in the `.ac` file.

**Animations.** The surfaces turn about their hinge lines with the JSBSim
positions, for example

$$
\theta_{anim} = k\cdot 57.296\,\delta_e\ \text{[deg]},
$$

where $\delta_e$ is `fcs/elevator-pos-rad`. FlightGear's `rotate` animation
turns the opposite way to the right-hand rule about its axis, so each factor is
negated in the file. This was checked on screen: with positive flap and elevator
the trailing edges go down, and the ailerons and rudder move the right way.
The gear legs fold by 95° as `gear-pos-norm` goes from 1 to 0, and the
propeller spins with `propulsion/prop-rpm`.

**Flying it yourself.** Install FlightGear 2020.3 or newer, then from the
`flight_dynamics` folder:

```bash
fgfs --aircraft-dir=$PWD/flightgear/MaleUAV --aircraft=MaleUAV --airport=BIKF --runway=01
```

There is no FlightGear autopilot for this aircraft, so it is flown by hand.
Remember that the spiral mode is unstable (it doubles in about 15 s): a bank
left alone keeps growing.

## 7.9 Recording the mission in FlightGear

`render_flightgear.py` replays the JSBSim mission log in FlightGear. FlightGear
runs with its flight model switched off (`--fdm=null`). For each video frame the
script sends the logged position, attitude and control positions over
FlightGear's telnet interface, waits for a few FlightGear frames and grabs the
screen. On a machine without a display it starts a virtual X display (Xvfb).

The mission is placed at Keflavík (BIKF), runway 01. Its threshold is at
63.964483° N, 22.605446° W, the runway points true north, and it is 3050 m long
and 60 m wide, long enough for the 664 m ground roll.

**Mapping the flat frame to the globe.** For small distances,

$$
\Delta\phi = \frac{n}{R_M},\qquad \Delta\lambda = \frac{e}{R_N\cos\phi_0},
$$

with the WGS-84 radii at the threshold latitude $\phi_0 = 63.96°$:

$$
R_N = \frac{a}{\sqrt{1 - e^2\sin^2\phi_0}} = 6\,395\,443\ \text{m},\qquad
R_M = \frac{a(1 - e^2)}{(1 - e^2\sin^2\phi_0)^{3/2}} = 6\,387\,150\ \text{m}.
$$

**Example.** A point 1000 m north and 500 m east of the threshold:

$$
\Delta\phi = \frac{1000}{6\,387\,150} = 1.566\times10^{-4}\ \text{rad} = 0.008970°,
$$

$$
\Delta\lambda = \frac{500}{6\,395\,443\times\cos63.96°} = \frac{500}{2\,807\,500} = 0.010205° .
$$

**Height and terrain.** The mission is flown over a flat field. The real
ground around Keflavík is not flat, and the runway itself climbs from 33.8 m at
the south end to 44.0 m at the north end. So the height above the runway is
added to the runway's own elevation during the take-off and landing. Above
200 m it is added to the terrain under the track instead, which FlightGear's
`fgelev` tool reads along the route. Between 20 and 200 m the two are blended.
The lowest clearance above the terrain while airborne is 32 m.

**Reference point.** FlightGear places the model by its reference point at
the nose, while the log holds the CG. The nose is 2.091 m ahead of the CG and
0.073 m below it, so in body axes (FRD) $\mathbf r_b = (2.091,\ 0,\ 0.073)$ m and

$$
\mathbf p_{nose} = \mathbf p_{CG} + R_{b\to n}\,\mathbf r_b ,
$$

where $R_{b\to n}$ is the body-to-north-east-down rotation. Leaving this out
would draw the aircraft 2.1 m too far back.

**Video.** As in Chapter 6, the take-off and landing run in real time and the
cruise up to 100 times faster. The camera switches between chase views,
two fixed cameras beside the runway for lift-off and touch-down, and a wide
view during the loiter. The fixed cameras zoom to keep the aircraft about the
same size on the screen:

$$
\text{fov} = 2\arctan\frac{20\ \text{m}}{d},\qquad 5° \le \text{fov} \le 50°,
$$

so at $d = 200$ m the field of view is $2\arctan(0.1) = 11.4°$.

```bash
python scripts/render_flightgear.py                   # MP4 + GIF (about 20 min on 4 cores)
python scripts/render_flightgear.py --preview 10 2700 6230   # single frames
```

The captured frames are stored first and encoded after FlightGear has
closed, so the video encoder does not slow FlightGear down.

## 7.10 Limits

- The scenery is FlightGear's default scenery, without online scenery
  downloads or live weather. The weather is a fixed clear summer day.
- The video replays the JSBSim log; FlightGear does not fly the aircraft
  itself during the recording.
- The JSBSim aircraft uses the same aerodynamic data as the Python model.
  The agreement checks the equations of motion, the integration and the gear,
  not the aerodynamic data.
