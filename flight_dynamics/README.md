# Flight dynamics and mission simulation

A 6-DoF flight model of the final MALE UAV design, an autopilot designed from it, and a full automatic mission (takeoff, climb to 18,000 ft, survey route, loiter, descent and landing) shown in 3D.

![3D mission](results/media/male_uav_mission.gif)

All design values come from `Final_report.pdf` and `calculations/Study05_UAV.vsp3`, I did not change any of them.

## Steps

| Step | Notes | Code |
|---|---|---|
| 1. Geometry, mass, CG, inertia, landing gear | [docs/01_mass_and_geometry.md](docs/01_mass_and_geometry.md) | `male_uav/aircraft.py` |
| 2. Aerodynamic derivatives (vortex lattice + report data) | [docs/02_aerodynamics.md](docs/02_aerodynamics.md) | `male_uav/vlm.py`, `aero_database.py`, `aerodynamics.py` |
| 3. Equations of motion, engine, atmosphere, wind | [docs/03_equations_of_motion.md](docs/03_equations_of_motion.md) | `male_uav/dynamics.py`, `propulsion.py`, `atmosphere.py` |
| 4. Trim, linearization, dynamic modes | [docs/04_trim_and_stability.md](docs/04_trim_and_stability.md) | `male_uav/trim.py` |
| 5. Autopilot | [docs/05_autopilot.md](docs/05_autopilot.md) | `male_uav/autopilot.py` |
| 6. Guidance, mission, 3D animation | [docs/06_guidance_mission_3d.md](docs/06_guidance_mission_3d.md) | `male_uav/guidance.py`, `mission.py`, `visual_model.py`, `scene3d.py` |

In each note I derive the equations first and then work one example with the aircraft's own numbers.

## Results

| | Value |
|---|---|
| Lift-curve slope, VLM vs Flow5 | 6.07 vs 6.22 rad⁻¹ |
| Neutral point / static margin | 52.8% MAC / 17.9% MAC |
| Cruise trim (18,000 ft, 70 KCAS) | α = 0.76°, δe = +2.1°, 39.9 hp, L/D = 29.2 |
| Cruise fuel flow | 8.14 kg/h |
| Short period | ωn = 4.05 rad/s, ζ = 0.59 |
| Phugoid | T = 25.2 s, ζ = 0.027 (Lanchester: 21.6 s, 0.024) |
| Dutch roll | ωn = 2.01 rad/s, ζ = 0.20 (0.54 with yaw damper) |
| Spiral | unstable, doubles in 15.9 s, the autopilot holds it |
| Full mission | 104 min, 18.0 kg fuel, touchdown at 0.25 m/s sink rate |

## How to run

Python 3.10+.

```bash
cd flight_dynamics
pip install -r requirements.txt

python -m scripts.run_analysis        # trim, modes, autopilot gains, figures
python -m scripts.run_mission         # fly the mission (~3 min)
python -m scripts.make_plots          # mission figures
python -m scripts.render_mission_3d   # 3D animation (slow)
python -m pytest tests
```

On Windows or macOS set `MUJOCO_GL=glfw` before rendering.

## Assumptions and limits

- The moments of inertia are my estimates from the mass table, the report does not give them.
- Table 18 in the report puts the MTOW CG at 35% MAC but the text says 25%. I used the table.
- In the OpenVSP file the wing and tails are 0.46 m further back than in the mass table. I used the report position.
- Fuselage and propeller effects on stability are semi-empirical. Propeller slipstream on the tail is not modeled.
- No ground effect, no compressibility, flat Earth.
- Stall is a smooth blend to a flat-plate model, not a real post-stall model.
- In the descent the gear is lowered to work as a speed brake, because the aircraft is very clean (L/D ≈ 29). I did not check if the real gear can be extended at that speed.
