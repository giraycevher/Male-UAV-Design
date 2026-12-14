# Flight dynamics, autopilot and the mission in FlightGear

A six-degree-of-freedom flight model of the converged MALE UAV design, an
autopilot designed from it, and a complete automatic mission (take-off, climb
to 18,000 ft, survey route, loiter, descent, approach and landing). The same
aircraft is written as a JSBSim flight model, checked against the Python model,
and the mission is recorded in FlightGear at Keflavík (BIKF).

![Mission in FlightGear](results/media/male_uav_flightgear.gif)

Full video (3 minutes, 1280×720): [`results/media/male_uav_flightgear.mp4`](results/media/male_uav_flightgear.mp4)

Everything is built from `Final_report.pdf` and `calculations/Study05_UAV.vsp3`;
no design value is changed.

## What is in here

| Step | Document | Code |
|---|---|---|
| 1. Geometry, mass, CG, inertia, landing gear | [docs/01_mass_and_geometry.md](docs/01_mass_and_geometry.md) | `male_uav/aircraft.py` |
| 2. Aerodynamic derivatives (vortex-lattice + report data) | [docs/02_aerodynamics.md](docs/02_aerodynamics.md) | `male_uav/vlm.py`, `aero_database.py`, `aerodynamics.py` |
| 3. Equations of motion, engine, atmosphere, wind | [docs/03_equations_of_motion.md](docs/03_equations_of_motion.md) | `male_uav/dynamics.py`, `propulsion.py`, `atmosphere.py` |
| 4. Trim, linearisation, dynamic modes | [docs/04_trim_and_stability.md](docs/04_trim_and_stability.md) | `male_uav/trim.py` |
| 5. Autopilot design | [docs/05_autopilot.md](docs/05_autopilot.md) | `male_uav/autopilot.py` |
| 6. Guidance and the full mission | [docs/06_guidance_and_mission.md](docs/06_guidance_and_mission.md) | `male_uav/guidance.py`, `mission.py` |
| 7. JSBSim model, comparison, FlightGear video | [docs/07_jsbsim_flightgear.md](docs/07_jsbsim_flightgear.md) | `male_uav/jsbsim_plant.py`, `visual_model.py`, `scripts/build_jsbsim_model.py`, `build_flightgear_model.py`, `compare_jsbsim.py`, `render_flightgear.py` |

Each document derives its equations step by step and then works one numeric
example with the aircraft's own numbers.

## Main results

| | Value |
|---|---|
| Aircraft lift-curve slope, VLM vs Flow5 | 6.07 vs 6.22 rad⁻¹ (−2.4 %) |
| Neutral point (with fuselage) / static margin | 52.8 % MAC / 17.9 % MAC |
| Cruise trim (18,000 ft, 70 KCAS) | α = 0.76°, δe = +2.1°, 39.9 hp, L/D = 29.2 |
| Cruise fuel flow | 8.14 kg/h (38 h on full fuel at MTOW) |
| Short period | ωn = 4.05 rad/s, ζ = 0.59 |
| Phugoid | T = 25.2 s, ζ = 0.027 (Lanchester: 21.6 s, 0.024) |
| Dutch roll | ωn = 2.01 rad/s, ζ = 0.20 (0.54 with the yaw damper) |
| Spiral | unstable, doubles in 15.9 s (held by the autopilot) |
| Complete mission | 104 min, 18.0 kg fuel, touch-down at 0.25 m/s sink rate |
| Same mission in JSBSim | 104 min, 18.0 kg fuel, touch-down at 0.26 m/s sink rate |
| Trim, Python vs JSBSim (5 cases) | α and δe within 0.02° |

## Running it

Python 3.10 or newer.

```bash
cd flight_dynamics
pip install -r requirements.txt

python -m male_uav.aero_database      # rebuild results/aero_derivatives.json (optional)
python -m scripts.run_analysis        # trim table, modes, autopilot gains, figures
python -m scripts.run_mission         # fly the mission -> results/mission_log.npz (~3 min)
python -m scripts.make_plots          # mission figures
python scripts/build_jsbsim_model.py      # write flightgear/MaleUAV/MaleUAV.xml (JSBSim)
python scripts/build_flightgear_model.py  # write the FlightGear 3D model and aircraft files
python scripts/compare_jsbsim.py     # trims, modes and the full mission in both models (a few minutes)
python scripts/render_flightgear.py  # MP4 + GIF from FlightGear (about 20 min on 4 cores)
python -m pytest tests                # checks; RUN_SLOW=1 also flies the full mission
```

The FlightGear video needs FlightGear 2020.3 or newer (`fgfs` and `fgelev` on
the PATH). On a machine without a display the script starts a virtual display
(Xvfb). To look at single frames: `python scripts/render_flightgear.py --preview 10 2700 6230`.

To fly the aircraft yourself in FlightGear (by hand; the spiral mode is unstable):

```bash
fgfs --aircraft-dir=$PWD/flightgear/MaleUAV --aircraft=MaleUAV --airport=BIKF --runway=01
```

## Folder layout

```
flight_dynamics/
├── male_uav/          # the model (importable package)
├── scripts/           # analysis, mission, plots, JSBSim and FlightGear
├── flightgear/MaleUAV/ # JSBSim flight model and FlightGear aircraft package
├── tests/             # pytest checks against hand formulas and the report
├── docs/              # derivations with worked examples
└── results/
    ├── aero_derivatives.json, trim_table.json, modes.json, autopilot_gains.json
    ├── mission_log.npz, mission_events.json
    ├── jsbsim/        # Python vs JSBSim comparison
    ├── figures/       # PNG plots
    └── media/         # FlightGear video (GIF, MP4)
```

## Assumptions and limits

- **Moments of inertia are estimates** from the mass table with assumed item
  positions and sizes (the report gives none).
- **CG position.** Report Table 18 puts the MTOW CG at 35 % MAC, while the text
  says 25 % MAC. The model uses the table numbers.
- **OpenVSP position.** The OpenVSP file places the wing and tails 0.46 m
  further aft than the report's mass table. The model uses the report position.
- **Fuselage and propeller effects** on stability are semi-empirical
  (Multhopp, Raymer, DATCOM); the propeller slipstream over the tail is not modelled.
- **No ground effect**, no compressibility (Mach < 0.2), flat non-rotating Earth
  (JSBSim uses a rotating WGS-84 Earth; the results agree, see Chapter 7).
- **Stall** is a smooth blend to a flat-plate model fitted to the report
  $C_{L_{max}}$ values; it is not a validated post-stall model.
- In the descent the gear is lowered as a speed brake to steepen the idle
  descent of a very clean aircraft (L/D ≈ 29). Whether the real gear may be
  extended at 36 m/s EAS is not checked.
