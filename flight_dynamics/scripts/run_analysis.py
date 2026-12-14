"""Trim, linearisation, dynamic modes, autopilot gains and step responses.

    python -m scripts.run_analysis [--rebuild-aero]      (from flight_dynamics/)

Writes results/trim_table.json, results/modes.json, results/autopilot_gains.json
and the figures results/figures/{pole_map,autopilot_steps,aero_validation}.png
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from male_uav import aero_database
from male_uav.atmosphere import density, RHO0, G0
from male_uav.autopilot import Autopilot, tf_coefficients, design_gains, wrap
from male_uav.dynamics import Plant, Controls, quat_to_euler, quat_to_dcm, IDX
from male_uav.trim import trim_level, linearise, modes

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "results" / "figures"
D2R, KT, FT = math.pi / 180, 0.514444, 0.3048
H_CRUISE = 18000 * FT
VA_CRUISE = 70 * KT / math.sqrt(density(H_CRUISE) / RHO0)     # 70 KCAS -> 47.7 m/s TAS


def classify(md):
    """Name the longitudinal / lateral modes from their eigenvalues."""
    out = {}
    osc = sorted([m for m in md if m["eig"].imag > 1e-6], key=lambda m: m["wn"])
    real = sorted([m for m in md if abs(m["eig"].imag) < 1e-6 and abs(m["eig"].real) > 1e-6],
                  key=lambda m: m["eig"].real)
    return osc, real


def step_responses(plant, gains, tr):
    """Nonlinear closed-loop responses at cruise: bank, altitude and speed steps."""
    out = {}
    cases = {"bank": dict(phi_c=20 * D2R), "altitude": dict(dh=50.0), "airspeed": dict(dV=3.0)}
    for name, cmd in cases.items():
        ap = Autopilot(gains, de_trim=tr.de)
        x = tr.x.copy()
        x[2] = -tr.h
        ap.alt.reset(tr.theta)
        ap.spd_thr.reset(tr.throttle, tr.throttle)
        log = []
        dt, t = 0.01, 0.0
        u = Controls(de=tr.de, throttle=tr.throttle, gear_down=False)
        plant.derivative(x, u, np.zeros(3), np.zeros(3), record=True)
        while t < (40.0 if name != "airspeed" else 120.0):
            phi, theta, psi = quat_to_euler(x[6:10])
            L = plant.last
            qbar = L["qbar"]
            h = -x[2]
            phi_c = cmd.get("phi_c", 0.0) if t > 1.0 else 0.0
            h_c = tr.h + (cmd.get("dh", 0.0) if t > 1.0 else 0.0)
            V_c = tr.Va + (cmd.get("dV", 0.0) if t > 1.0 else 0.0)
            theta_c = ap.alt(float(np.clip(h_c - h, -8, 8)) if name != "altitude" else h_c - h, dt)
            if name == "altitude":
                theta_c = float(np.clip(theta_c, -10 * D2R, 10 * D2R))
            u = Controls(de=ap.pitch(theta_c, theta, x[11], qbar),
                         da=ap.roll(phi_c, phi, x[10], qbar, dt),
                         dr=ap.yaw_damper(x[12], qbar, dt),
                         throttle=ap.spd_thr(V_c - L["Va"], dt, ff=tr.throttle), gear_down=False)
            x = plant.step(x, u, np.zeros(3), np.zeros(3), dt)
            t += dt
            log.append((t, phi, theta, h - tr.h, plant.last["Va"] - tr.Va, u.da, u.de, u.dr, u.throttle,
                        phi_c, theta_c, plant.last["beta"]))
        out[name] = np.array(log)
    return out


def yaw_damper_sweep(A, B, gains=(0.0, 0.4, 0.8, 1.2), tau=1.0):
    """Dutch roll with a washout yaw damper  dr = k (r - x),  x_dot = (r - x)/tau."""
    n = A.shape[0]
    out = []
    for k in gains:
        Ac = np.zeros((n + 1, n + 1))
        Ac[:n, :n] = A
        Ac[:n, 2] += B[:, 1] * k          # state 2 = r, input 1 = rudder
        Ac[:n, n] -= B[:, 1] * k
        Ac[n, 2], Ac[n, n] = 1 / tau, -1 / tau
        dr = max((e for e in np.linalg.eigvals(Ac) if abs(e.imag) > 0.3), key=lambda e: abs(e))
        out.append(dict(k_yd=k, wn=abs(dr), zeta=-dr.real / abs(dr)))
    return out


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--rebuild-aero", action="store_true")
    args = ap_.parse_args()
    if args.rebuild_aero or not (RES / "aero_derivatives.json").exists():
        aero_database.build()
    FIG.mkdir(parents=True, exist_ok=True)
    plant = Plant()

    # ------------------------------------------------------------------ trims
    conds = {
        "cruise_18000ft_70KCAS": (VA_CRUISE, H_CRUISE, 0.0, 0, False),
        "climb_SL_Vy": (27.54, 300.0, 0.0, 0, False),
        "loiter_10000ft_1.2Vs": (None, 10000 * FT, 0.0, 0, False),
        "approach_26EAS_flap40_3deg": (26.0 / math.sqrt(density(300) / RHO0), 300.0, -3 * D2R, 40, True),
    }
    trims = {}
    for k, (Va, h, gam, flap, gear) in conds.items():
        if Va is None:
            # minimum-power speed V_mp = sqrt(2W/(rho S)) (K/3CD0)^(1/4); the parabolic polar
            # puts it at CL = sqrt(3 CD0/K) = 1.65, above CLmax, so it is limited to 1.2 V_stall
            W = plant.m0 * G0
            q_S = 0.5 * density(h) * plant.aero.S
            v_mp = math.sqrt(W / q_S) * (plant.aero.m["K"] / (3 * plant.aero.m["CD0"])) ** 0.25
            v_s = math.sqrt(W / (q_S * plant.aero.m["CLmax_clean"]))
            Va = max(v_mp, 1.2 * v_s)
        tr = trim_level(plant, Va, h, gam, flap, gear)
        L = plant.last
        trims[k] = dict(Va=Va, EAS=Va * math.sqrt(density(h) / RHO0), h=h, gamma_deg=gam / D2R,
                        alpha_deg=tr.alpha / D2R, theta_deg=tr.theta / D2R, de_deg=tr.de / D2R,
                        throttle=tr.throttle, CL=L["CL"], CD=L["CD"], L_over_D=L["CL"] / L["CD"],
                        thrust_N=L["thrust"], shaft_power_hp=L["power"] / 745.7,
                        fuel_flow_kg_h=L["power"] * 0.45 * 0.45359237 / 745.7, residual=tr.residual)
    (RES / "trim_table.json").write_text(json.dumps(trims, indent=2))
    print(json.dumps(trims["cruise_18000ft_70KCAS"], indent=2))

    # --------------------------------------------------------- modes (cruise)
    tr = trim_level(plant, VA_CRUISE, H_CRUISE)
    lin = linearise(plant, tr)
    mlon, mlat = modes(lin["A_lon"]), modes(lin["A_lat"])
    osc_lon, _ = classify(mlon)
    osc_lat, real_lat = classify(mlat)
    phug, sp = osc_lon[0], osc_lon[-1]
    dutch = osc_lat[-1]
    roll = real_lat[0]
    spiral = max(real_lat, key=lambda m: m["eig"].real)
    LD = trims["cruise_18000ft_70KCAS"]["L_over_D"]
    res = dict(
        condition="MTOW, 18,000 ft, 70 KCAS",
        short_period=dict(wn=sp["wn"], zeta=sp["zeta"], period_s=sp["period"]),
        phugoid=dict(wn=phug["wn"], zeta=phug["zeta"], period_s=phug["period"],
                     lanchester_period_s=math.pi * math.sqrt(2) * VA_CRUISE / G0,
                     lanchester_zeta=1 / (math.sqrt(2) * LD)),
        dutch_roll=dict(wn=dutch["wn"], zeta=dutch["zeta"], period_s=dutch["period"]),
        roll_subsidence=dict(eig=roll["eig"].real, tau_s=-1 / roll["eig"].real),
        spiral=dict(eig=spiral["eig"].real,
                    time_to_double_s=math.log(2) / spiral["eig"].real if spiral["eig"].real > 0 else None,
                    time_to_half_s=math.log(2) / -spiral["eig"].real if spiral["eig"].real < 0 else None),
        yaw_damper_sweep=yaw_damper_sweep(lin["A_lat"], lin["B_lat"]),
        A_lon=lin["A_lon"].tolist(), B_lon=lin["B_lon"].tolist(),
        A_lat=lin["A_lat"].tolist(), B_lat=lin["B_lat"].tolist(),
    )
    (RES / "modes.json").write_text(json.dumps(res, indent=2))
    print({k: v for k, v in res.items() if not k.startswith(("A_", "B_"))})

    # ---------------------------------------------------------------- gains
    tf = tf_coefficients(plant, tr, lin)
    gains = design_gains(tf, tr.Va, {"k_yd": 0.8})
    gd = {k: v for k, v in asdict(gains).items()}
    (RES / "autopilot_gains.json").write_text(json.dumps(gd, indent=2, default=float))

    # pole map
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for a, md, title in ((ax[0], mlon, "Longitudinal (u, w, q, θ, h)"), (ax[1], mlat, "Lateral (v, p, r, φ, ψ)")):
        e = np.array([m["eig"] for m in md])
        a.scatter(e.real, e.imag, marker="x", s=70, color="#c0392b")
        a.axvline(0, color="k", lw=0.8)
        a.axhline(0, color="k", lw=0.5)
        a.set_title(title)
        a.set_xlabel("Re(λ) [1/s]")
        a.set_ylabel("Im(λ) [rad/s]")
        a.grid(alpha=0.3)
    ax[0].annotate(f"short period\nωn={sp['wn']:.2f}, ζ={sp['zeta']:.2f}", (sp["eig"].real, sp["eig"].imag),
                   xytext=(10, -30), textcoords="offset points", fontsize=8)
    ax[0].annotate(f"phugoid T={phug['period']:.1f} s", (phug["eig"].real, phug["eig"].imag),
                   xytext=(-90, 20), textcoords="offset points", fontsize=8)
    ax[1].annotate(f"Dutch roll\nωn={dutch['wn']:.2f}, ζ={dutch['zeta']:.2f}", (dutch["eig"].real, dutch["eig"].imag),
                   xytext=(10, -30), textcoords="offset points", fontsize=8)
    ax[1].annotate(f"roll τ={-1 / roll['eig'].real:.2f} s", (roll["eig"].real, 0), xytext=(5, 15),
                   textcoords="offset points", fontsize=8)
    ax[1].annotate(f"spiral λ={spiral['eig'].real:+.3f}", (spiral["eig"].real, 0), xytext=(-20, -25),
                   textcoords="offset points", fontsize=8)
    fig.suptitle("Open-loop eigenvalues at cruise (MTOW, 18,000 ft, 70 KCAS)")
    fig.tight_layout()
    fig.savefig(FIG / "pole_map.png", dpi=130)
    plt.close(fig)

    # step responses
    st = step_responses(plant, gains, tr)
    fig, ax = plt.subplots(2, 3, figsize=(13, 6.5))
    b = st["bank"]
    ax[0, 0].plot(b[:, 0], b[:, 9] / D2R, "k--", label="φ command")
    ax[0, 0].plot(b[:, 0], b[:, 1] / D2R, label="φ")
    ax[0, 0].plot(b[:, 0], b[:, 11] / D2R, label="β (sideslip)")
    ax[0, 0].set_title("Bank-angle step 20°")
    ax[1, 0].plot(b[:, 0], b[:, 5] / D2R, label="aileron command")
    ax[1, 0].plot(b[:, 0], b[:, 7] / D2R, label="rudder (yaw damper)")
    a = st["altitude"]
    ax[0, 1].plot(a[:, 0], np.where(a[:, 0] > 1, 50, 0), "k--", label="h command")
    ax[0, 1].plot(a[:, 0], a[:, 3], label="Δh [m]")
    ax[0, 1].set_title("Altitude step +50 m")
    ax[1, 1].plot(a[:, 0], a[:, 2] / D2R, label="θ [deg]")
    ax[1, 1].plot(a[:, 0], a[:, 6] / D2R, label="elevator [deg]")
    v = st["airspeed"]
    ax[0, 2].plot(v[:, 0], np.where(v[:, 0] > 1, 3, 0), "k--", label="V command")
    ax[0, 2].plot(v[:, 0], v[:, 4], label="ΔV [m/s]")
    ax[0, 2].plot(v[:, 0], v[:, 3] / 10, label="Δh/10 [m]")
    ax[0, 2].set_title("Airspeed step +3 m/s")
    ax[1, 2].plot(v[:, 0], v[:, 8], label="throttle")
    for a_ in ax.ravel():
        a_.grid(alpha=0.3)
        a_.legend(fontsize=8)
        a_.set_xlabel("t [s]")
    fig.suptitle("Closed-loop responses of the nonlinear 6-DoF model at cruise")
    fig.tight_layout()
    fig.savefig(FIG / "autopilot_steps.png", dpi=130)
    plt.close(fig)

    # aerodynamic validation
    d = json.loads((RES / "aero_derivatives.json").read_text())
    rows = [("Wing CLα [1/rad]", d["vlm"]["CLa_wing"], d["derived"]["helmbold_wing"], "Helmbold"),
            ("Aircraft CLα [1/rad]", d["vlm"]["CLa"], d["report"]["CLa"], "Flow5"),
            ("CL at α=0", d["vlm"]["CL0"], d["report"]["CL0"], "Flow5"),
            ("Neutral point h_n", d["vlm"]["hn"], d["report"]["hn"], "report"),
            ("dε/dα", d["vlm"]["deda"], d["report"]["deda"], "report")]
    fig, ax = plt.subplots(figsize=(8, 3.6))
    y = np.arange(len(rows))
    ax.barh(y + 0.2, [r[1] for r in rows], 0.38, label="vortex lattice (this work)", color="#2e86c1")
    ax.barh(y - 0.2, [r[2] for r in rows], 0.38, label="reference", color="#aab7b8")
    for i, r in enumerate(rows):
        ax.text(max(r[1], r[2]) * 1.02, i, f"{100 * (r[1] / r[2] - 1):+.1f} % vs {r[3]}", va="center", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xscale("log")
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title("Vortex-lattice model against the report and Helmbold's equation")
    fig.tight_layout()
    fig.savefig(FIG / "aero_validation.png", dpi=130)
    plt.close(fig)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
