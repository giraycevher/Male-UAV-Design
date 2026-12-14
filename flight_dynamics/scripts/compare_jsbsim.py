"""Cross-check the Python flight model against JSBSim.

    python scripts/build_jsbsim_model.py      (writes the JSBSim aircraft)
    python scripts/compare_jsbsim.py          (from the flight_dynamics folder)

Three comparisons, all with the same aircraft data:

1. Trim at cruise, loiter, climb, descent and approach (alpha, elevator,
   throttle).
2. Dynamic modes.  Both models are released from trim with a small
   disturbance, the controls held fixed, and a linear model x[k+1] = F x[k]
   is fitted to the free response by least squares; the continuous
   eigenvalues are ln(eig(F)) / dt.  The same fit is applied to both models,
   so the comparison does not depend on how each one is linearised.
3. The full mission flown by the same autopilot on both models.

Outputs: results/jsbsim/compare.json, results/jsbsim/mission_log.npz,
results/figures/jsbsim_vs_python.png
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from male_uav.dynamics import Plant, Controls, quat_to_euler  # noqa: E402
from male_uav.trim import trim_level, linearise, modes  # noqa: E402
from male_uav.autopilot import tf_coefficients, design_gains  # noqa: E402
from male_uav.mission import Mission, KT, PHASES  # noqa: E402
from male_uav import jsbsim_plant as jp  # noqa: E402

RES = ROOT / "results"
OUT = RES / "jsbsim"
D2R = math.pi / 180
ZERO3 = np.zeros(3)

TRIM_CASES = [
    # name, Va [m/s], h [m], gamma [deg], flap [deg], gear down
    ("cruise 18000 ft, 70 KCAS", 70 * KT / math.sqrt(0.69798 / 1.225), 18000 * 0.3048, 0.0, 0, False),
    ("loiter 10000 ft, 1.2 Vs", 34.0, 3048.0, 0.0, 0, False),
    ("climb 1500 m, 30 m/s, +5 deg", 30.0, 1500.0, 5.0, 0, False),
    ("descent 3000 m, 42 m/s, -4 deg", 42.0, 3000.0, -4.0, 15, False),
    ("approach 300 m, 26 m/s, -3 deg", 26.0, 300.0, -3.0, 40, True),
]


# ------------------------------------------------------------------ trims
def compare_trims(plant, fdm):
    rows = []
    for name, Va, h, g, flap, gear in TRIM_CASES:
        a = trim_level(plant, Va, h, g * D2R, flap, gear)
        b = jp.trim_level(fdm, Va, h, g * D2R, flap, gear, guess=(a.alpha, a.de, a.throttle))
        rows.append(dict(case=name, Va=Va, h=h,
                         python=dict(alpha_deg=math.degrees(a.alpha), de_deg=math.degrees(a.de),
                                     throttle=a.throttle, thrust_N=float(plant.last["thrust"]),
                                     residual=a.residual),
                         jsbsim=dict(alpha_deg=math.degrees(b["alpha"]), de_deg=math.degrees(b["de"]),
                                     throttle=b["throttle"], thrust_N=b["thrust"],
                                     residual=b["residual"])))
    return rows


# ------------------------------------------------------------------ modes
LON_STATES, LAT_STATES = ["u", "w", "q", "theta"], ["v", "p", "r", "phi"]


def _features(x):
    phi, theta, _ = quat_to_euler(x[6:10])
    return dict(u=x[3], v=x[4], w=x[5], p=x[10], q=x[11], r=x[12], phi=phi, theta=theta)


def free_response(stepper, x0, kicks, T, dt=0.02, sample=0.1):
    runs = []
    for kick in kicks:
        x = stepper.reset(x0, kick)
        ys, t, nxt = [], 0.0, 0.0
        while t < T - 1e-9:
            if t >= nxt - 1e-9:
                ys.append(_features(x))
                nxt += sample
            x = stepper.step(dt)
            t += dt
        runs.append(ys)
    return runs


def fit_modes(runs, names, ref, sample=0.1):
    X1, X2 = [], []
    scale = np.array([max(np.std([y[n] for run in runs for y in run]), 1e-9) for n in names])
    for run in runs:
        Y = (np.array([[y[n] for n in names] for y in run]) - ref) / scale
        X1.append(Y[:-1]); X2.append(Y[1:])
    X1, X2 = np.vstack(X1), np.vstack(X2)
    F = np.linalg.lstsq(X1, X2, rcond=None)[0].T
    lam = np.log(np.linalg.eigvals(F).astype(complex)) / sample
    return lam


def describe(lam):
    out = []
    for l in sorted(lam, key=lambda z: -abs(z)):
        if l.imag < -1e-9:
            continue
        wn = abs(l)
        d = dict(re=float(l.real), im=float(l.imag), wn=float(wn))
        if abs(l.imag) > 1e-9:
            d.update(zeta=float(-l.real / wn), period_s=float(2 * math.pi / l.imag))
        else:
            d.update(time_constant_s=float(-1 / l.real) if l.real < 0 else None,
                     doubling_s=float(math.log(2) / l.real) if l.real > 0 else None)
        out.append(d)
    return out


class PyStepper:
    def __init__(self, plant, u):
        self.p, self.u = plant, u

    def reset(self, x0, kick):
        self.x = x0.copy()
        for i, v in kick.items():
            self.x[i] += v
        return self.x

    def step(self, dt):
        self.x = self.p.step(self.x, self.u, ZERO3, ZERO3, dt)
        return self.x


class JsbStepper:
    def __init__(self, u):
        self.u = u

    def reset(self, x0, kick):
        self.p = jp.JSBSimPlant()
        x = x0.copy()
        for i, v in kick.items():
            x[i] += v
        self.p._start(x, self.u)
        self.x = self.p.state()
        return self.x

    def step(self, dt):
        self.x = self.p.step(self.x, self.u, ZERO3, ZERO3, dt)
        return self.x


def compare_modes(plant, fdm):
    Va, h = TRIM_CASES[0][1], TRIM_CASES[0][2]
    a = trim_level(plant, Va, h)
    b = jp.trim_level(fdm, Va, h, guess=(a.alpha, a.de, a.throttle))
    lin = linearise(plant, a)
    lon_kicks = [{3: 1.0}, {5: 0.5}, {11: 0.02}]
    lat_kicks = [{4: 1.0}, {10: 0.05}, {12: 0.02}]
    res = {}
    for name, stepper, x0 in (
        ("python", PyStepper(plant, a.u), a.x),
        ("jsbsim", JsbStepper(Controls(de=b["de"], throttle=b["throttle"], gear_down=False)),
         _trim_state(plant, Va, h, b["alpha"])),
    ):
        f0 = _features(x0)
        # 90 s holds three phugoid cycles.  Longer runs are spoilt in JSBSim:
        # the rotating Earth gives the unstable spiral mode a small push and
        # the bank that follows feeds back into pitch after about 100 s.
        lon = free_response(stepper, x0, lon_kicks, 90.0)
        lat = free_response(stepper, x0, lat_kicks, 40.0)
        res[name] = dict(
            longitudinal=describe(fit_modes(lon, LON_STATES, np.array([f0[n] for n in LON_STATES]))),
            lateral=describe(fit_modes(lat, LAT_STATES, np.array([f0[n] for n in LAT_STATES]))))
    res["python_linearised"] = dict(longitudinal=describe(np.array([m["eig"] for m in modes(lin["A_lon"])])),
                                    lateral=describe(np.array([m["eig"] for m in modes(lin["A_lat"])])))
    return res


def _trim_state(plant, Va, h, alpha):
    x = np.zeros(19)
    x[2] = -h
    x[3], x[5] = Va * math.cos(alpha), Va * math.sin(alpha)
    from male_uav.dynamics import euler_to_quat
    x[6:10] = euler_to_quat(0.0, alpha, 0.0)
    return x


# ---------------------------------------------------------------- mission
def fly_mission(plant):
    p0 = Plant()
    tr = trim_level(p0, TRIM_CASES[0][1], TRIM_CASES[0][2])
    gains = design_gains(tf_coefficients(p0, tr, linearise(p0, tr)), tr.Va, {"k_yd": 0.8})
    m = Mission(plant, gains)
    t0 = time.time()
    log = m.run(t_max=12000.0, verbose=False)
    td = [e for e in m.events if e[1] == "TOUCHDOWN"]
    summary = dict(
        flight_time_s=round(m.t, 1), fuel_used_kg=round(float(m.x[18]), 2),
        touchdown_sink_rate_ms=round(-float(td[0][2]), 2) if td else None,
        touchdown_north_m=round(float(td[0][3]), 1) if td else None,
        stop_north_m=round(float(m.x[0]), 1), centreline_error_at_stop_m=round(float(m.x[1]), 2),
        events=[dict(t=round(e[0], 2), event=e[1], value=round(float(e[2]), 2),
                     north=round(float(e[3]), 1), east=round(float(e[4]), 1)) for e in m.events],
        wall_time_s=round(time.time() - t0, 1))
    return log, summary


def plot(py, js, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(12, 7.5))
    for L, lab, st in ((py, "Python model", "-"), (js, "JSBSim", "--")):
        t = L["t"] / 60
        ax[0, 0].plot(t, L["h"] / 0.3048 / 1000, st, lw=1.2, label=lab)
        ax[0, 1].plot(t, L["eas"] / KT, st, lw=1.0, label=lab)
        ax[1, 0].plot(L["e"] / 1000, L["n"] / 1000, st, lw=1.0, label=lab)
        ax[1, 1].plot(t, L["fuel"], st, lw=1.2, label=lab)
    ax[0, 0].set(xlabel="time [min]", ylabel="altitude [1000 ft]", title="Altitude")
    ax[0, 1].set(xlabel="time [min]", ylabel="EAS [kt]", title="Equivalent airspeed")
    ax[1, 0].set(xlabel="east [km]", ylabel="north [km]", title="Ground track")
    ax[1, 0].set_aspect("equal")
    ax[1, 1].set(xlabel="time [min]", ylabel="fuel used [kg]", title="Fuel burnt")
    for a in ax.flat:
        a.grid(alpha=0.3)
        a.legend(loc="best", fontsize=8)
    fig.suptitle("Same mission and autopilot on the Python model and on JSBSim")
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plant, fdm = Plant(), jp.new_fdm()
    print("trims ...", flush=True)
    trims = compare_trims(plant, fdm)
    for r in trims:
        print(f"  {r['case']:32s} alpha {r['python']['alpha_deg']:6.2f} / {r['jsbsim']['alpha_deg']:6.2f}"
              f"  de {r['python']['de_deg']:6.2f} / {r['jsbsim']['de_deg']:6.2f}"
              f"  thr {r['python']['throttle']:.3f} / {r['jsbsim']['throttle']:.3f}")
    print("modes ...", flush=True)
    md = compare_modes(plant, fdm)
    for k, v in md.items():
        print(" ", k)
        for grp in ("longitudinal", "lateral"):
            for d in v[grp]:
                print("    ", grp[:3], {kk: round(vv, 4) if isinstance(vv, float) else vv for kk, vv in d.items()})
    print("mission on JSBSim ...", flush=True)
    log, summary = fly_mission(jp.JSBSimPlant())
    np.savez_compressed(OUT / "mission_log.npz", **{k: v.astype(np.float32) if v.dtype == float else v
                                                     for k, v in log.items()})
    py_summary = json.loads((RES / "mission_events.json").read_text())
    keys = ["flight_time_s", "fuel_used_kg", "touchdown_sink_rate_ms", "touchdown_north_m",
            "stop_north_m", "centreline_error_at_stop_m"]
    mission = {k: dict(python=py_summary[k], jsbsim=summary[k]) for k in keys}
    mission["jsbsim_events"] = summary["events"]
    print(json.dumps({k: v for k, v in mission.items() if k != "jsbsim_events"}, indent=1))
    (OUT / "compare.json").write_text(json.dumps(dict(trims=trims, modes=md, mission=mission,
                                                      phases=PHASES), indent=2))
    plot(dict(np.load(RES / "mission_log.npz")), log, RES / "figures" / "jsbsim_vs_python.png")
    print("wrote results/jsbsim/compare.json, results/jsbsim/mission_log.npz, "
          "results/figures/jsbsim_vs_python.png")


if __name__ == "__main__":
    main()
