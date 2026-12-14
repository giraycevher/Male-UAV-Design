"""Fly the complete demonstration mission and save the time history.

    python -m scripts.run_mission          (from the flight_dynamics folder)

Output: results/mission_log.npz (every 0.1 s) and results/mission_events.json
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from male_uav.dynamics import Plant
from male_uav.trim import trim_level, linearise
from male_uav.autopilot import tf_coefficients, design_gains
from male_uav.mission import Mission, PHASES, KT

RES = Path(__file__).resolve().parents[1] / "results"


def main():
    plant = Plant()
    tr = trim_level(plant, 70 * KT / np.sqrt(0.69798 / 1.225), 18000 * 0.3048)
    lin = linearise(plant, tr)
    gains = design_gains(tf_coefficients(plant, tr, lin), tr.Va, {"k_yd": 0.8})
    m = Mission(plant, gains)
    t0 = time.time()
    log = m.run(t_max=12000.0)
    print(f"simulated {m.t:.0f} s in {time.time() - t0:.0f} s")
    RES.mkdir(exist_ok=True)
    np.savez_compressed(RES / "mission_log.npz", **{k: v.astype(np.float32) if v.dtype == float else v
                                                     for k, v in log.items()})
    td = [e for e in m.events if e[1] == "TOUCHDOWN"]
    summary = dict(
        events=[dict(t=round(e[0], 2), event=e[1], value=round(float(e[2]), 2),
                     north=round(float(e[3]), 1), east=round(float(e[4]), 1)) for e in m.events],
        phases=PHASES,
        flight_time_s=round(m.t, 1),
        fuel_used_kg=round(float(m.x[18]), 2),
        touchdown_sink_rate_ms=round(-float(td[0][2]), 2) if td else None,
        touchdown_north_m=round(float(td[0][3]), 1) if td else None,
        stop_north_m=round(float(m.x[0]), 1),
        centreline_error_at_stop_m=round(float(m.x[1]), 2),
    )
    (RES / "mission_events.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
