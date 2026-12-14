"""Mission figures from results/mission_log.npz.

    python -m scripts.make_plots          (from flight_dynamics/)
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "results" / "figures"
FT, KT, D2R = 0.3048, 0.514444, math.pi / 180
PH = ["take-off", "rotate", "initial climb", "climb", "cruise", "loiter", "descent", "approach",
      "flare", "landing roll", "stopped"]
COL = ["#7f8c8d", "#95a5a6", "#a9cce3", "#5dade2", "#58d68d", "#f5b041", "#af7ac5", "#ec7063",
       "#e74c3c", "#7f8c8d", "#7f8c8d"]


def shade(ax, t, ph, tmin=None, tmax=None):
    edges = np.nonzero(np.diff(ph))[0]
    starts = np.r_[0, edges + 1]
    ends = np.r_[edges, len(ph) - 1]
    for s, e in zip(starts, ends):
        a, b = t[s], t[e]
        if tmax is not None and (b < tmin or a > tmax):
            continue
        ax.axvspan(a, b, color=COL[int(ph[s])], alpha=0.15, lw=0)


def main():
    L = dict(np.load(RES / "mission_log.npz"))
    ev = json.loads((RES / "mission_events.json").read_text())
    t = L["t"].astype(float)
    ph = L["phase"].astype(int)
    FIG.mkdir(parents=True, exist_ok=True)
    tm = t / 60

    # ---- overview time histories
    fig, ax = plt.subplots(4, 1, figsize=(12, 10), sharex=True)
    ax[0].plot(tm, L["h"] / FT, color="k")
    ax[0].set_ylabel("altitude [ft]")
    ax[1].plot(tm, L["eas"] / KT, label="indicated (EAS)")
    ax[1].plot(tm, L["Va"] / KT, label="true airspeed", alpha=0.7)
    ax[1].set_ylabel("airspeed [kt]")
    ax[1].legend(fontsize=8, loc="upper right")
    ax[2].plot(tm, L["phi"] / D2R, label="bank φ", lw=0.8)
    ax[2].plot(tm, L["theta"] / D2R, label="pitch θ", lw=0.8)
    ax[2].plot(tm, L["alpha"] / D2R, label="angle of attack α", lw=0.8)
    ax[2].set_ylabel("angle [deg]")
    ax[2].legend(fontsize=8, ncol=3, loc="upper right")
    ax[3].plot(tm, 100 * L["pwr"], label="engine power [%]")
    ax[3].plot(tm, L["fuel"], label="fuel burnt [kg]")
    ax[3].plot(tm, L["flap"], label="flap [deg]")
    ax[3].set_ylabel("")
    ax[3].legend(fontsize=8, ncol=3, loc="upper left")
    ax[3].set_xlabel("mission time [min]")
    for a in ax:
        shade(a, tm, ph)
        a.grid(alpha=0.3)
    handles = [plt.Rectangle((0, 0), 1, 1, color=COL[i], alpha=0.3) for i in range(9)]
    fig.legend(handles, PH[:9], ncol=9, loc="upper center", bbox_to_anchor=(0.5, 0.965), fontsize=8, frameon=False)
    fig.suptitle(f"Complete mission, {t[-1] / 60:.0f} min, take-off to full stop", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIG / "mission_overview.png", dpi=120)
    plt.close(fig)

    # ---- ground track + 3D path
    fig = plt.figure(figsize=(13, 5.5))
    ax = fig.add_subplot(1, 2, 1)
    for p in range(11):
        m = ph == p
        if m.any():
            ax.plot(L["e"][m] / 1000, L["n"][m] / 1000, ".", ms=0.8, color=COL[p], label=PH[p])
    ax.plot([0, 0], [0, 1.5], color="k", lw=3)
    ax.set_xlabel("east [km]")
    ax.set_ylabel("north [km]")
    ax.set_aspect("equal")
    ax.grid(alpha=0.3)
    ax.legend(markerscale=12, fontsize=7, loc="lower right")
    ax.set_title("Ground track")
    ax3 = fig.add_subplot(1, 2, 2, projection="3d")
    for p in range(11):
        m = ph == p
        if m.any():
            ax3.plot(L["e"][m] / 1000, L["n"][m] / 1000, L["h"][m] / 1000, color=COL[p], lw=1.2)
    ax3.set_xlabel("east [km]")
    ax3.set_ylabel("north [km]")
    ax3.set_zlabel("altitude [km]")
    ax3.view_init(28, -125)
    ax3.set_title("Flight path")
    fig.tight_layout()
    fig.savefig(FIG / "mission_track.png", dpi=120)
    plt.close(fig)

    # ---- take-off and landing details
    td = [e for e in ev["events"] if e["event"] == "TOUCHDOWN"][0]
    fig, ax = plt.subplots(2, 2, figsize=(12, 7))
    m = t < 80
    ax[0, 0].plot(L["n"][m], L["h"][m] - L["h"][0], label="wheel height above runway [m]")
    ax[0, 0].plot(L["n"][m], L["eas"][m], label="EAS [m/s]")
    ax[0, 0].plot(L["n"][m], L["theta"][m] / D2R, label="pitch [deg]")
    ax[0, 0].axvline([e["north"] for e in ev["events"] if e["event"] == "ROTATE"][0], color="k", ls=":")
    ax[0, 0].set_xlim(0, 900)
    ax[0, 0].set_ylim(-2, 40)
    ax[0, 0].set_xlabel("distance along the runway [m]")
    ax[0, 0].set_title("Take-off (flaps 15, full power)")
    ax[0, 1].plot(t[m], L["gear"][m], label="gear (1 = down)")
    ax[0, 1].plot(t[m], L["flap"][m] / 15, label="flap / 15 deg")
    ax[0, 1].plot(t[m], L["de"][m] / D2R / 10, label="elevator / 10 deg")
    ax[0, 1].set_xlabel("t [s]")
    ax[0, 1].set_title("Configuration changes after lift-off")
    k = (t > td["t"] - 70) & (t < td["t"] + 25)
    ax[1, 0].plot(L["n"][k], L["h"][k] - L["h"][-1], label="wheel height [m]")
    gs = np.maximum((250 - L["n"][k]) * math.tan(3 * D2R), 0)
    ax[1, 0].plot(L["n"][k], gs, "k--", lw=0.8, label="3° glide slope to the aim point")
    ax[1, 0].plot(L["n"][k], L["eas"][k], label="EAS [m/s]")
    ax[1, 0].plot(L["n"][k], L["theta"][k] / D2R, label="pitch [deg]")
    ax[1, 0].axvline(0, color="grey", lw=3, alpha=0.5)
    ax[1, 0].set_ylim(-6, 40)
    ax[1, 0].set_xlabel("north [m] (runway threshold at 0)")
    ax[1, 0].set_title("Final approach, flare and touchdown")
    ax[1, 1].plot(t[k] - td["t"], L["vd"][k], label="sink rate [m/s]")
    ax[1, 1].plot(t[k] - td["t"], L["N_gear"][k] / (L["mass"][k] * 9.80665), label="gear load / weight")
    ax[1, 1].plot(t[k] - td["t"], L["brake"][k], label="brake")
    ax[1, 1].set_xlabel("time from touchdown [s]")
    ax[1, 1].set_title(f"Touchdown at {td['value'] * -1:.2f} m/s sink, {td['north']:.0f} m past the threshold")
    for a in ax.ravel():
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "takeoff_landing.png", dpi=120)
    plt.close(fig)

    # ---- control activity during the loiter
    k = ph == 5
    fig, ax = plt.subplots(figsize=(12, 3.5))
    ax.plot(tm[k], L["de"][k] / D2R, label="elevator")
    ax.plot(tm[k], L["da"][k] / D2R, label="aileron")
    ax.plot(tm[k], L["dr"][k] / D2R, label="rudder")
    ax.plot(tm[k], L["phi"][k] / D2R, label="bank", alpha=0.6)
    ax.set_xlabel("mission time [min]")
    ax.set_ylabel("deg")
    ax.set_title("Loiter: control deflections in wind (6 m/s from the west) and light turbulence")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=4)
    fig.tight_layout()
    fig.savefig(FIG / "loiter_controls.png", dpi=120)
    plt.close(fig)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
