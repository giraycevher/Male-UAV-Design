# MALE UAV Conceptual Design

This is our term project for MAK473 Unmanned Aircraft Design at TOBB ETÜ. We did the conceptual design of a Medium-Altitude Long-Endurance (MALE) UAV for an RFP with 11 requirements. The main ones were 24 h endurance, 150 kg payload and a landing stall speed below 40 KCAS.

Authors: Giray Cevher Eser, Fatih Mehmet Gönül

![OpenVSP isometric view](figures/openvsp/isometric_view.jpg)

## Overview

We started with Raymer's historical and statistical relations for the first sizing. Then we converged the design again with a component weight build-up, a parasite drag analysis in OpenVSP and a 3D lifting-surface analysis in Flow5.

| Parameter | Value |
|---|---|
| Gross takeoff mass | 1464.5 kg |
| Operating empty mass | 1002.7 kg |
| Fuel (usable + 5% trapped) | 311.8 kg |
| Payload | 150 kg |
| Wing area / span / AR | 27.683 m² / 23.53 m / 20 |
| Wing airfoil / tail airfoil | NACA 4415 / NACA 0009 |
| Wing loading | 518.7 N/m² |
| Engine | Continental TSIO-360, 220 HP, 3-blade tractor, D = 1.90 m |
| Configuration | Shoulder wing, single boom, T-tail, tricycle gear, EO/IR payload under the nose |
| CD0 (cruise, OpenVSP) | 0.01605 |
| (L/D)max (cruise, Flow5) | 31.42 |

## Requirements

| Requirement | RFP | Result |
|---|---|---|
| Payload | ≥ 150 kg | 150 kg |
| Landing stall speed | ≤ 40 KCAS | 38.8 KCAS |
| Clean stall speed | ≤ 50 KCAS | 47.4 KCAS |
| Cruise speed | 70 KCAS | 70 KCAS |
| Cruise ceiling | > 18,000 ft | Met |
| Service ceiling | > 24,000 ft | Met |
| Max rate of climb (SL) | > 1200 fpm | ≈ 1487 fpm |
| Endurance | > 24 h | ≈ 33.6 h |
| Operation radius | > 2000 km | ≈ 4165 km |
| Takeoff distance (ISA +30 °C) | < 2000 m | 376 m |

These are conceptual-level numbers from the Breguet equations and panel methods, not flight test values.

## What we found

- The component weight build-up and the historical regression were close: empty weight fraction 0.660 vs 0.643. The gross mass went from 1483.06 kg to 1464.54 kg after the second iteration.
- Our first CD0 guess (0.025) was too pessimistic. OpenVSP gave 0.01605. With this, (L/D)max went from 22.4 to 31.4 and the fuel mass dropped from 380.8 kg to 311.8 kg.
- The first layout had a pusher propeller. When we put the full geometry together in 3D, the 1.90 m propeller disk and the T-tail did not fit well at the back, and the tail would be in the slipstream. We changed it to a tractor and moved the payload under the nose. This also moved the CG forward, and the aircraft became statically stable in all loading cases (static margin 23–34% MAC).

## Airfoil selection

We compared eight airfoils in XFLR5 (NACA 2415, 4415, 23015, 65(2)-415, 63(2)-615, S1223, E423, FX 63-137) and chose NACA 4415. It gives enough Cl,max (1.667, we needed 1.497), it has the 15% thickness we wanted and it stalls gradually, which is good for a T-tail aircraft.

![Airfoil comparison](figures/xflr5_airfoil_comparison/airfoil_comparison_overview.jpg)

## Geometry and aerodynamics

Final tractor geometry in OpenVSP:

| Top | Front | Side |
|---|---|---|
| ![Top view](figures/openvsp/top_view.jpg) | ![Front view](figures/openvsp/front_view.jpg) | ![Side view](figures/openvsp/side_view.jpg) |

Parasite drag from OpenVSP (CD0 = 0.01605 at 18,000 ft, 0.01631 at sea level):

![Parasite drag at cruise](figures/openvsp/parasite_drag_cruise_18000ft.jpg)

Flow5 model (wing and tails only, no fuselage or propeller) and the cruise polars:

![Flow5 panel model](figures/flow5_results/panel_model_wing_and_tail.jpg)

| Lift curve | Drag polar | Efficiency |
|---|---|---|
| ![CL vs alpha](figures/flow5_results/cl_vs_alpha.jpg) | ![Drag polar](figures/flow5_results/drag_polar_cl_vs_cd.jpg) | ![CL/CD vs alpha](figures/flow5_results/cl_over_cd_vs_alpha.jpg) |

## Design evolution

The pusher version we started with (the red disk at the tail is the propeller):

| Isometric | Rear view | Side |
|---|---|---|
| ![Pusher isometric](figures/design_evolution/pusher_isometric_view.jpg) | ![Pusher rear view](figures/design_evolution/pusher_rear_view.jpg) | ![Pusher side view](figures/design_evolution/pusher_side_view.jpg) |

## Files

- `Final_report.pdf`: the full report with the method, equations and trade studies
- `calculations/`: Excel sizing sheets and the XFLR5, OpenVSP and Flow5 project files
- `figures/`: outputs of these tools

`calculations/UAV_design_calculations.xlsx` has the first sizing iteration (1483.06 kg, CD0 = 0.025). The converged values are in Section 10 of the report.

## Limitations

- AR = 20 was fixed, we did not do an AR trade study.
- The S1223 polar has unconverged points, so we did not use it.
- The sea-level (L/D)max from Flow5 (34.12) does not agree with the cruise value, so we treat it as provisional. No result depends on it.
- The negative stall limit in the V-n diagram comes from a 2D polar.
- Parasite drag does not include antennas, SATCOM fairing, cooling inlets or gear doors. With a 7% allowance CD0 becomes about 0.0172 and endurance drops to about 32.5 h.

## Flight dynamics (my addition after the course)

After the course I wanted to see how this aircraft actually flies, so I built a 6-DoF flight model of the final design in Python with a simple autopilot. It flies a full mission by itself: takeoff, climb to 18,000 ft, a survey route, loiter, descent and landing. This part is not in the report, I did it on my own. Details are in [`flight_dynamics/`](flight_dynamics/README.md).

![3D mission simulation](flight_dynamics/results/media/male_uav_mission.gif)

## License

Report and analysis: CC BY 4.0.
