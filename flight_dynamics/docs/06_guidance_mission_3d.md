# 6. Guidance, the full mission, and the 3D animation

Code: [`male_uav/guidance.py`](../male_uav/guidance.py),
[`male_uav/mission.py`](../male_uav/mission.py),
[`male_uav/visual_model.py`](../male_uav/visual_model.py),
[`male_uav/scene3d.py`](../male_uav/scene3d.py),
[`scripts/render_mission_3d.py`](../scripts/render_mission_3d.py)

## 6.1 Path following

The guidance laws come from Beard & McLain, Ch. 10. Both turn a path into a
course command $\chi_c$ for the course loop of Section 5.2.

**Straight line** through point $\mathbf r$ with unit direction $\mathbf q$. The path
course is $\chi_q = \operatorname{atan2}(q_e, q_n)$ and the cross-track error is

$$
e_{py} = -\sin\chi_q\,(p_n - r_n) + \cos\chi_q\,(p_e - r_e).
$$

The commanded course points back to the line, more steeply the further away
the aircraft is, but never more than $\chi_\infty$ off the line direction:

$$
\chi_c = \chi_q - \chi_\infty\,\frac{2}{\pi}\arctan(k_{path}\,e_{py}),\qquad
\chi_\infty = 60°,\quad k_{path} = 0.004\ \text{m}^{-1}.
$$

**Numeric example.** 250 m right of the line:
$\chi_c - \chi_q = -60°\times\frac{2}{\pi}\arctan(1.0) = -60°\times0.5 = -30°$, so the
aircraft heads back at 30°. At 25 m the correction is only 3.4°, so the
approach is smooth.

**Orbit** of centre $\mathbf c$, radius $\rho$ and direction $\lambda$ (+1 clockwise).
With $d = |\mathbf p - \mathbf c|$ and $\varphi = \operatorname{atan2}(p_e - c_e, p_n - c_n)$:

$$
\chi_c = \varphi + \lambda\left(\frac{\pi}{2} + \arctan\!\left(k_{orbit}\frac{d - \rho}{\rho}\right)\right),
\qquad k_{orbit} = 4 .
$$

On the circle the command is tangent to it; outside it points inwards.

**Bank angle needed for an orbit.** In a steady coordinated turn of radius $R$,
$\tan\phi = V_g^2/(gR)$. For the 2.5 km loiter orbit at 47.7 m/s true airspeed
(plus up to 6 m/s of wind):
$\phi = \arctan(53.7^2 / (9.807\times2500)) = 6.7°$. The descent orbit of
2.2 km at lower speed needs 4° to 6°. The plots show these values.

**Waypoints** (Ch. 11): the aircraft follows the line from waypoint $i-1$ to $i$
until it crosses the half-plane through waypoint $i$ whose normal bisects the
two path segments, then switches to the next segment.

## 6.2 Mission phases

| Phase | What the autopilot does | Ends when |
|---|---|---|
| Take-off roll | full power, flaps 15°, nose-wheel steering on the centre line | $V_{EAS} = V_R = 23.5$ m/s |
| Rotate | pitch to 8° | wheels leave the ground |
| Initial climb | speed by pitch at 28.5 m/s, gear up at 15 m, flaps up at 150 m | 300 m |
| Climb | full power, speed by pitch at 30 m/s, orbit above the field | 18,000 ft |
| Cruise | 70 KCAS, altitude hold, four survey waypoints | last waypoint |
| Loiter | two laps of a 2.5 km orbit over the target area | 2 laps |
| Descent | idle, flaps 15°, gear down as speed brake, speed by pitch at 36 m/s, orbit | 330 m |
| Approach | centre-line capture, altitude hold at 330 m, then a 3° glide slope, flaps 40°, 26 m/s | 9 m wheel height |
| Flare | $\dot h_c = -(0.2 + h/5)$ m/s, then a hold-off to +3° pitch | wheels touch |
| Rollout | idle, nose down, brakes after 2 s, centre-line steering | stopped |

**Reference speeds.** With $W = 14\,362$ N at sea level the stall speeds are

$$
V_S = \sqrt{\frac{2W}{\rho S C_{L_{max}}}}:\qquad
V_{S,clean} = 24.4,\quad V_{S,TO} = 21.0,\quad V_{S,land} = 20.0\ \text{m/s}.
$$

So $V_R = 23.5 = 1.12\,V_{S,TO}$, $V_{climb} = 30 = 1.23\,V_{S,clean}$ and
$V_{app} = 26.0 = 1.30\,V_{S,land}$, the usual approach margin.

**Glide slope.** The commanded altitude on the approach is

$$
h_c(x) = (x_{TD} - x)\tan 3°,
$$

with the aim point $x_{TD} = 250$ m past the threshold. 3 km out this is 170 m.
The pitch command is the trim pitch for a 3° descent plus the altitude-loop
correction.

**Flare.** Below 9 m wheel height the sink-rate command shrinks with height,
$\dot h_c = -(0.2 + h/5)$, so the descent rate goes from about 2 m/s to 0.2 m/s
as the wheels approach the runway. Below 2.5 m the pitch command moves towards
+3° while the aircraft is still sinking, so the main wheels touch first.

## 6.3 Results of the complete mission

The mission runs with the steady wind and light turbulence of Section 3.10.

| Event | Time | Where / value |
|---|---|---|
| Lift-off | 9.6 s | 114 m down the runway |
| Gear up | 16.1 s | 16 m |
| Flaps up | 39.8 s | 151 m |
| Top of climb | 22 min | 18,000 ft (4.1 m/s average climb rate) |
| Survey route done, loiter starts | 43.7 min | |
| Loiter done, descent starts | 58.8 min | |
| Glide slope captured | 100.6 min | 5.2 km from the threshold |
| Touch-down | 103.8 min | 361 m past the threshold, sink rate 0.25 m/s |
| Full stop | 104.1 min | 663 m past the threshold, on the centre line |

Fuel burnt: 18.0 kg in 104 minutes.

![Mission overview](../results/figures/mission_overview.png)

![Ground track](../results/figures/mission_track.png)

![Take-off and landing](../results/figures/takeoff_landing.png)

![Loiter controls](../results/figures/loiter_controls.png)

**Climb check.** The climb from 300 m to 5486 m takes 1255 s, an average of
4.1 m/s. A hand calculation at sea level and 30 m/s, full power:

- power available 220 hp = 164.1 kW; the actuator disk gives $v_i = 11.4$ m/s and $T = 3287$ N, so $TV = 98.6$ kW;
- $C_L = 14\,362/(551.3\times27.683) = 0.941$, $C_D = 0.0300$, $D = 459$ N, so $DV = 13.8$ kW;
- rate of climb $= (TV - DV)/W = (98.6 - 13.8)\times10^3/14\,362 = 5.9$ m/s.

At 18,000 ft the power lapse of Section 3.8 leaves about half of the power, so
the climb rate falls towards the top of the climb; the 4.1 m/s average lies
between the two ends.

## 6.4 3D animation

The renderer replays the logged flight; it does not run the physics again.

**Aircraft model.** [`visual_model.py`](../male_uav/visual_model.py) builds the
airframe from the same numbers as the flight model: NACA 4415 wing sections
lofted between the root and tip chords, NACA 0009 tails, a super-elliptic
fuselage through the OpenVSP stations, the EO/IR ball, the satcom fairing, a
three-blade propeller and the tricycle gear. Flaps, ailerons, elevators and the
rudder are separate parts that rotate about their hinge lines with the logged
deflections, and the gear legs fold up when the gear retracts.

**Scene.** [`scene3d.py`](../male_uav/scene3d.py) builds a MuJoCo scene: a
1500 m runway with markings and edge lights, hangars, a tower, a ground
control station, a windsock, trees, 128 km of farmland and a sky with haze.

**Camera and time.** The video runs in real time for the take-off and landing
and up to 100 times faster in the cruise. The camera follows the aircraft
from different angles, switches to a fixed camera beside the runway for the
lift-off and the touch-down, and pulls back to a wide view of the whole route
during the loiter. The landing camera keys move with the actual touch-down time
read from `results/mission_events.json`, so they stay correct when the mission
changes.

The head-up display shows the phase, the mission time and the time-lapse
factor, altitude, indicated airspeed, vertical speed, heading, bank, pitch,
engine power, flaps, gear and fuel used; a small map shows the ground track.

Rendering is done off-screen with EGL, so it also runs on a machine without a
display:

```bash
MUJOCO_GL=egl python -m scripts.render_mission_3d
```
