"""JSBSim version of the aircraft, with the same interface as ``dynamics.Plant``.

The aircraft file ``flightgear/MaleUAV/MaleUAV.xml`` is written by
``scripts/build_jsbsim_model.py`` from the Python model.  JSBSim then solves
its own equations of motion: WGS-84 rotating Earth, US 1976 atmosphere, its
own landing-gear model and integrator (Adams-Bashforth, 200 Hz).

``JSBSimPlant`` subclasses ``Plant`` so that the mission manager, the trim
tables and the autopilot (all designed on the Python model) can fly the
JSBSim aircraft unchanged: only ``step`` is replaced.  The Python state
vector is rebuilt from JSBSim after every step, so the mission logic sees
exactly the same quantities in both runs.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .dynamics import Plant, Controls, NX, IDX, euler_to_quat, quat_to_dcm

FG_DIR = Path(__file__).resolve().parents[1] / "flightgear"
FT = 0.3048
LBF = 4.4482216153
SLUG = 14.593903
PSF = 47.880259
RHO = 515.378818

# Flat-Earth origin of the mission frame: south end of runway 01 at Keflavik
# (BIKF), Iceland, which is in the default FlightGear scenery.  From the
# FlightGear airport file: the runway is 60 m wide, about 3050 m long, true
# heading 0.0 deg (same as the mission plan) and its threshold is displaced
# 150 m; the field elevation is 170 ft.
LAT0, LON0 = 63.96448319, -22.60544552
RUNWAY_ELEV_FT = 170.0
A_WGS, E2_WGS = 6378137.0, 6.69437999014e-3


def _radii(lat_deg):
    s = math.sin(math.radians(lat_deg))
    w = math.sqrt(1 - E2_WGS * s * s)
    rn = A_WGS / w                               # prime vertical
    rm = A_WGS * (1 - E2_WGS) / w ** 3           # meridian
    return rm, rn


def new_fdm(dt=0.005, debug=0):
    import jsbsim
    fdm = jsbsim.FGFDMExec(root_dir=None)
    fdm.set_debug_level(debug)
    root = str(FG_DIR)
    fdm.set_aircraft_path(root)
    fdm.set_engine_path(root)
    fdm.set_systems_path(root)
    fdm.set_dt(dt)          # before loading: the FCS components take their time step from it
    if not fdm.load_model("MaleUAV"):
        raise RuntimeError("could not load flightgear/MaleUAV/MaleUAV.xml")
    return fdm


def set_controls(fdm, u: Controls):
    fdm["fcs/elevator-cmd-rad"] = u.de
    fdm["fcs/aileron-cmd-rad"] = u.da
    fdm["fcs/rudder-cmd-rad"] = u.dr
    fdm["fcs/throttle-cmd-norm"] = min(max(u.throttle, 0.0), 1.0)
    fdm["fcs/flap-cmd-deg"] = u.flap_deg
    fdm["gear/gear-cmd-norm"] = 1.0 if u.gear_down else 0.0
    fdm["fcs/left-brake-cmd-norm"] = u.brake
    fdm["fcs/right-brake-cmd-norm"] = u.brake
    fdm["fcs/steer-cmd-rad"] = u.steer


def set_ic(fdm, h, uvw, euler, pqr=(0.0, 0.0, 0.0), lat=LAT0, lon=LON0):
    """Initial condition in the mission frame (h above flat ground at 0 m)."""
    fdm["ic/lat-geod-deg"] = lat
    fdm["ic/long-gc-deg"] = lon
    fdm["ic/terrain-elevation-ft"] = 0.0
    fdm["ic/h-agl-ft"] = h / FT
    fdm["ic/phi-rad"], fdm["ic/theta-rad"], fdm["ic/psi-true-rad"] = euler
    fdm["ic/u-fps"], fdm["ic/v-fps"], fdm["ic/w-fps"] = (c / FT for c in uvw)
    fdm["ic/p-rad_sec"], fdm["ic/q-rad_sec"], fdm["ic/r-rad_sec"] = pqr


def body_accelerations(fdm):
    """[udot vdot wdot pdot qdot rdot] in SI units (body axes)."""
    return np.array([fdm["accelerations/udot-ft_sec2"] * FT, fdm["accelerations/vdot-ft_sec2"] * FT,
                     fdm["accelerations/wdot-ft_sec2"] * FT, fdm["accelerations/pdot-rad_sec2"],
                     fdm["accelerations/qdot-rad_sec2"], fdm["accelerations/rdot-rad_sec2"]])


def trim_level(fdm, Va, h, gamma=0.0, flap_deg=0.0, gear_down=False, guess=(0.02, 0.0, 0.3)):
    """Wings-level trim of the JSBSim aircraft (same unknowns as trim.trim_level).

    The actuators are bypassed while JSBSim's trim flag is set, so each
    evaluation is one ``run_ic`` with the surfaces at their commanded value.
    """
    from scipy.optimize import least_squares

    fdm.set_trim_status(True)

    def res(z):
        alpha, de, thr = z
        theta = alpha + gamma
        set_ic(fdm, h, (Va * math.cos(alpha), 0.0, Va * math.sin(alpha)), (0.0, theta, 0.0))
        set_controls(fdm, Controls(de=de, throttle=thr, flap_deg=flap_deg, gear_down=gear_down))
        fdm["fcs/flap-pos-deg"] = flap_deg
        fdm.run_ic()
        fdm.run_ic()            # second pass: alpha-dot from consistent accelerations
        a = body_accelerations(fdm)
        return np.array([a[0], a[2], a[4] * 10.0])

    sol = least_squares(res, list(guess), bounds=([-0.3, -0.45, 0.0], [0.4, 0.3, 1.0]),
                        diff_step=1e-6, xtol=1e-12, ftol=1e-12)
    res(sol.x)
    fdm.set_trim_status(False)
    alpha, de, thr = sol.x
    return dict(alpha=float(alpha), de=float(de), throttle=float(thr),
                theta=float(alpha + gamma), residual=float(np.linalg.norm(sol.fun)),
                thrust=fdm["propulsion/thrust-N"], power=fdm["propulsion/shaft-power-W"],
                CL=fdm["aero/coefficient/CL-total"], CD=fdm["aero/coefficient/CD-total"],
                fuel_flow=fdm["propulsion/fuel-flow-kgps"] * 3600.0)


class JSBSimPlant(Plant):
    """Drop-in replacement for ``Plant`` that integrates with JSBSim."""

    def __init__(self, dt_fdm=0.005, settle_s=3.0, **kw):
        super().__init__(**kw)
        self.fdm = new_fdm(dt_fdm)
        self.dt_fdm = dt_fdm
        self.settle_s = settle_s
        self.started = False
        self.rm, self.rn = _radii(LAT0)
        self.clat = math.cos(math.radians(LAT0))

    # ----------------------------------------------------------- frames
    def ned_to_latlon(self, n, e):
        return (LAT0 + math.degrees(n / self.rm),
                LON0 + math.degrees(e / (self.rn * self.clat)))

    def _start(self, x, u: Controls):
        fdm = self.fdm
        phi, theta, psi = _euler(x[6:10])
        lat, lon = self.ned_to_latlon(x[0], x[1])
        set_ic(fdm, -x[2], x[3:6], (phi, theta, psi), x[10:13], lat, lon)
        set_controls(fdm, u)
        fdm["fcs/flap-pos-deg"] = u.flap_deg
        fdm.set_trim_status(True)          # servos and engine start at their commands
        fdm.run_ic()
        fdm.set_trim_status(False)
        on_ground = -x[2] < 3.0
        if on_ground and self.settle_s > 0:
            # let the struts settle with the brakes set before brake release
            parked = Controls(flap_deg=u.flap_deg, gear_down=True, brake=1.0)
            set_controls(fdm, parked)
            for _ in range(int(self.settle_s / self.dt_fdm)):
                fdm.run()
        # an FCS integrator keeps its own state, so count fuel from here on
        self.fuel0 = fdm["propulsion/fuel-burned-kg"]
        self.t0 = fdm.get_sim_time()
        self.started = True

    # -------------------------------------------------------------- step
    def step(self, x, u: Controls, wind_ned, gust_b, dt):
        if not self.started:
            self._start(x, u)
        fdm = self.fdm
        set_controls(fdm, u)
        R = quat_to_dcm(x[6:10])
        w = np.asarray(wind_ned, float) + R @ np.asarray(gust_b, float)
        fdm["atmosphere/wind-north-fps"] = w[0] / FT
        fdm["atmosphere/wind-east-fps"] = w[1] / FT
        fdm["atmosphere/wind-down-fps"] = w[2] / FT
        for _ in range(max(1, int(round(dt / self.dt_fdm)))):
            fdm.run()
        return self.state()

    def state(self):
        fdm = self.fdm
        lat, lon = fdm["position/lat-geod-deg"], fdm["position/long-gc-deg"]
        xn = np.zeros(NX)
        xn[0] = math.radians(lat - LAT0) * self.rm
        xn[1] = math.radians(lon - LON0) * self.rn * self.clat
        xn[2] = -fdm["position/h-agl-ft"] * FT
        xn[3:6] = [fdm["velocities/u-fps"] * FT, fdm["velocities/v-fps"] * FT,
                   fdm["velocities/w-fps"] * FT]
        xn[6:10] = euler_to_quat(fdm["attitude/phi-rad"], fdm["attitude/theta-rad"],
                                 fdm["attitude/psi-rad"])
        xn[10:13] = [fdm["velocities/p-rad_sec"], fdm["velocities/q-rad_sec"],
                     fdm["velocities/r-rad_sec"]]
        xn[13] = fdm["fcs/elevator-pos-rad"]
        xn[14] = fdm["fcs/aileron-pos-rad"]
        xn[15] = fdm["fcs/rudder-pos-rad"]
        xn[16] = fdm["propulsion/power-fraction"]
        xn[17] = fdm["aero/alpha-rad"]
        xn[18] = fdm["propulsion/fuel-burned-kg"] - self.fuel0
        T = fdm["propulsion/thrust-N"]
        self.last = dict(
            Va=fdm["velocities/vt-fps"] * FT, alpha=fdm["aero/alpha-rad"], beta=fdm["aero/beta-rad"],
            qbar=fdm["aero/qbar-psf"] * PSF, CL=fdm["aero/coefficient/CL-total"],
            CD=fdm["aero/coefficient/CD-total"], Cm=fdm["aero/coefficient/Cm-total"],
            thrust=T, power=fdm["propulsion/shaft-power-W"],
            rho=fdm["atmosphere/rho-slugs_ft3"] * RHO,
            N_gear=max(-fdm["forces/fbz-gear-lbs"] * LBF, 0.0), stall_blend=0.0,
            Fa=np.array([fdm["forces/fbx-aero-lbs"], fdm["forces/fby-aero-lbs"],
                         fdm["forces/fbz-aero-lbs"]]) * LBF,
            mass=fdm["inertia/mass-slugs"] * SLUG)
        return xn


def _euler(q):
    from .dynamics import quat_to_euler
    return quat_to_euler(q)
