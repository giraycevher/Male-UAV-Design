"""Mission manager: a complete flight from brake release to full stop.

Phases
    TAKEOFF_ROLL  full power, flaps 15, nose-wheel steering on the centre line
    ROTATE        pitch to 8 deg at V_R = 1.1 V_S(TO)
    INITIAL_CLIMB airspeed-by-pitch at V_2, gear up at 15 m, flaps up at 150 m
    CLIMB         spiral climb in an orbit above the field, full power, V_Y
    CRUISE        70 KCAS altitude hold along the survey waypoints
    LOITER        two laps of a 2.5 km orbit over the target area
    DESCENT       idle-power orbit, flaps 15, airspeed-by-pitch
    APPROACH      centre-line capture, altitude hold, then a 3 deg glide slope
    FLARE         exponential flare  h_dot_c = -(h + h0)/tau
    ROLLOUT       idle, nose down, wheel brakes, centre-line steering
    STOPPED

All guidance and control runs at the simulation step; everything is logged
every ``log_dt`` seconds for plotting and for the 3D renderer.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .atmosphere import Wind, density, RHO0
from .autopilot import Autopilot, Gains, PI, wrap
from .dynamics import Plant, Controls, IDX, quat_to_euler, quat_to_dcm, D2R
from .guidance import WaypointPath, follow_line, follow_orbit, wrap_to
from .trim import trim_level

G = 9.80665
KT = 0.514444


def eas(Va, h):
    return Va * math.sqrt(density(h) / RHO0)


@dataclass
class MissionPlan:
    runway_heading: float = 0.0                 # north
    runway_length: float = 1500.0
    touchdown_x: float = 250.0                  # aim point on the runway [m]
    glide_slope: float = 3.0 * D2R
    v_rotate: float = 23.5                      # EAS [m/s]
    v_climb_initial: float = 28.5
    v_climb: float = 30.0                       # close to V_Y, clean
    v_cruise: float = 70 * KT                   # 70 KCAS ~ 36.0 m/s EAS
    v_descent: float = 36.0
    v_approach: float = 26.0
    h_cruise: float = 18000 * 0.3048
    climb_orbit: tuple = (5500.0, 2500.0, 2600.0)          # centre n, e, radius
    waypoints: tuple = ((10000.0, 0.0), (22000.0, 14000.0), (12000.0, 30000.0),
                        (-6000.0, 26000.0))
    loiter: tuple = (-12000.0, 14000.0, 2500.0)
    loiter_laps: float = 2.0
    descent_orbit: tuple = (-11000.0, -2500.0, 2200.0)
    h_approach: float = 330.0


PHASES = ["TAKEOFF_ROLL", "ROTATE", "INITIAL_CLIMB", "CLIMB", "CRUISE", "LOITER",
          "DESCENT", "APPROACH", "FLARE", "ROLLOUT", "STOPPED"]


class TrimTable:
    """Elevator and throttle feed-forward from trims on an EAS grid."""

    def __init__(self, plant: Plant, h=600.0):
        self.v = np.arange(24.0, 52.0, 2.0)
        self.tab = {}
        for flap in (0, 15, 40):
            de, thr, th = [], [], []
            for ve in self.v:
                Va = ve / math.sqrt(density(h) / RHO0)
                tr = trim_level(plant, Va, h, 0.0, flap, flap == 40)
                ok = tr.residual < 1e-3 and tr.alpha < 0.17
                de.append(tr.de if ok else np.nan)
                thr.append(tr.throttle if ok else np.nan)
                th.append(tr.theta if ok else np.nan)
            self.tab[flap] = [self._fill(np.array(a)) for a in (de, thr, th)]

    @staticmethod
    def _fill(a):
        good = ~np.isnan(a)
        idx = np.arange(len(a))
        return np.interp(idx, idx[good], a[good])

    def __call__(self, v_eas, flap):
        f = min((0, 15, 40), key=lambda k: abs(k - flap))
        de, thr, th = self.tab[f]
        return (float(np.interp(v_eas, self.v, de)), float(np.interp(v_eas, self.v, thr)),
                float(np.interp(v_eas, self.v, th)))


@dataclass
class Log:
    rows: list = field(default_factory=list)

    def add(self, **kw):
        self.rows.append(kw)

    def arrays(self):
        keys = self.rows[0].keys()
        return {k: np.array([r[k] for r in self.rows]) for k in keys}


class Mission:
    def __init__(self, plant: Plant, gains: Gains, plan: MissionPlan | None = None,
                 wind: Wind | None = None, seed=4):
        self.p = plant
        self.g = gains
        self.plan = plan or MissionPlan()
        self.wind = wind or Wind(seed=seed)
        self.ap = Autopilot(gains)
        self.tt = TrimTable(plant)
        plant.last = {}
        self.phase = "TAKEOFF_ROLL"
        self.t_phase = 0.0
        self.flap = 15.0
        self.flap_cmd = 15.0
        self.gear_down = True
        self.gear_pos = 1.0                      # 1 = down and locked (visual)
        self.path = None
        self.orbit_angle = 0.0
        self.orbit_prev = None
        self.td_time = None
        self.ve_f = 0.0
        self.ve_p = 0.0
        self.events = []
        self.fpa = PI(0.12, 0.04, -8 * D2R, 15 * D2R)      # flare: h_dot -> pitch
        zb = plant.gear[1].r_b[2] - 0.05                    # wheel below CG, static
        self.wheel_height = zb
        x0 = plant.initial_state([0.0, 0.0, -zb], [0, 0, 0],
                                 (0.0, 0.0, self.plan.runway_heading), throttle=0.0,
                                 on_ground=True)
        x0[IDX["alpha_f"]] = 0.0
        self.x = x0
        self.t = 0.0

    # ------------------------------------------------------------- helpers
    def set_phase(self, name):
        self.events.append((self.t, name, float(-self.x[2]), float(self.x[0]), float(self.x[1])))
        self.phase = name
        self.t_phase = 0.0

    def _state(self):
        x = self.x
        pos = x[0:3]
        R = quat_to_dcm(x[6:10])
        vg = R @ x[3:6]
        phi, theta, psi = quat_to_euler(x[6:10])
        h = -pos[2]
        Vgh = math.hypot(vg[0], vg[1])
        chi = math.atan2(vg[1], vg[0]) if Vgh > 6.0 else psi
        return pos, vg, phi, theta, psi, h, chi

    def _orbit_progress(self, pos, c):
        ang = math.atan2(pos[1] - c[1], pos[0] - c[0])
        if self.orbit_prev is not None:
            self.orbit_angle += abs(wrap(ang - self.orbit_prev))
        self.orbit_prev = ang

    # -------------------------------------------------------------- control
    def control(self, dt):
        P, ap, x = self.plan, self.ap, self.x
        pos, vg, phi, theta, psi, h, chi = self._state()
        p_, q_, r_ = x[10:13]
        last = self.p.last
        Va = last.get("Va", 0.0)
        qbar = max(last.get("qbar", 1.0), 1.0)
        ve = eas(Va, h)
        # the speed loops see a low-passed airspeed so that turbulence does
        # not make the controls chatter: tau = 2 s for the slow throttle loop,
        # tau = 0.7 s for the pitch loop (more lag there would let it cycle)
        self.ve_f += dt / 2.0 * (ve - self.ve_f)
        self.ve_p += dt / 0.7 * (ve - self.ve_p)
        vf, vp = self.ve_f, self.ve_p
        hdot = -vg[2]
        h_wheel = h - self.wheel_height
        u = Controls(flap_deg=self.flap, gear_down=self.gear_down)
        phase = self.phase
        bank_lim = 25 * D2R
        chi_c = None
        phi_c = 0.0

        # ---------------- ground phases
        if phase in ("TAKEOFF_ROLL", "ROLLOUT", "STOPPED"):
            de_ff, _, _ = self.tt(max(ve, 26.0), self.flap)
            e_y = pos[1]                                   # runway along +north
            e_psi = wrap(psi - P.runway_heading)
            u.steer = float(np.clip(-0.012 * e_y - 1.2 * e_psi, -0.35, 0.35))
            # positive rudder yaws the nose left (Cn_dr < 0), so the rudder works
            # with the same sign as the error, the nose wheel with the opposite sign
            u.dr = float(np.clip((0.06 * e_y + 3.0 * e_psi + 1.5 * r_), -0.4, 0.4))
            u.da = ap.roll(0.0, phi, p_, qbar, dt)
            if phase == "TAKEOFF_ROLL":
                u.throttle = 1.0
                u.de = 0.0
                if ve >= P.v_rotate:
                    self.set_phase("ROTATE")
            else:
                u.throttle = 0.0
                # lower the nose gently after touchdown, then hold it down
                u.de = min(self.t_phase * 2.0, 4.0) * D2R if phase == "ROLLOUT" else 0.0
                u.brake = 0.0 if self.t_phase < 2.0 else 0.6
                gs = math.hypot(vg[0], vg[1])
                if phase == "ROLLOUT" and gs < 0.3:
                    self.set_phase("STOPPED")
            return u

        # ---------------- airborne lateral guidance
        if phase in ("ROTATE", "INITIAL_CLIMB"):
            chi_c, _ = follow_line(pos, (0.0, 0.0), (1.0, 0.0), chi)
            bank_lim = 10 * D2R if h_wheel < 60 else 20 * D2R
        elif phase == "CLIMB":
            c = P.climb_orbit
            chi_c, _ = follow_orbit(pos, c[:2], c[2], +1, chi)
            bank_lim = 20 * D2R
        elif phase == "CRUISE":
            chi_c, _ = self.path.command(pos, chi)
        elif phase == "LOITER":
            c = P.loiter
            chi_c, _ = follow_orbit(pos, c[:2], c[2], -1, chi)
            self._orbit_progress(pos, c)
        elif phase == "DESCENT":
            c = P.descent_orbit
            chi_c, _ = follow_orbit(pos, c[:2], c[2], +1, chi)
            bank_lim = 20 * D2R
        elif phase in ("APPROACH", "FLARE"):
            chi_c, _ = follow_line(pos, (P.touchdown_x, 0.0), (1.0, 0.0), chi,
                                   chi_inf=math.radians(45), k_path=0.006)
            bank_lim = 20 * D2R if h_wheel > 60 else 8 * D2R
        if chi_c is not None:
            phi_c = ap.course(wrap_to(chi_c, chi), chi, dt, bank_lim)
        if phase == "FLARE" and h_wheel < 3.0:
            phi_c = 0.0
        u.da = ap.roll(phi_c, phi, p_, qbar, dt)
        u.dr = ap.yaw_damper(r_, qbar, dt)

        # ---------------- longitudinal
        de_ff, thr_ff, th_ff = self.tt(ve, self.flap)
        if phase == "ROTATE":
            theta_c = min(8 * D2R, theta + 3 * D2R)        # ~3 deg/s pitch rate
            u.throttle = 1.0
            if h_wheel > 3.0:
                self.set_phase("INITIAL_CLIMB")
                ap.spd_pitch.reset(theta)
        elif phase in ("INITIAL_CLIMB", "CLIMB"):
            v_c = P.v_climb_initial if phase == "INITIAL_CLIMB" else P.v_climb
            ap.spd_pitch.hi = 15 * D2R
            theta_c = ap.spd_pitch(v_c - vp, dt)
            u.throttle = 1.0
            if phase == "INITIAL_CLIMB":
                if self.gear_down and h_wheel > 15.0:
                    self.gear_down = False
                    self.events.append((self.t, "GEAR_UP", h, pos[0], pos[1]))
                if self.flap_cmd > 0 and h_wheel > 150.0:
                    self.flap_cmd = 0.0
                    self.events.append((self.t, "FLAPS_UP", h, pos[0], pos[1]))
                if h_wheel > 300.0 and self.flap <= 0.0:
                    self.set_phase("CLIMB")
            elif h > P.h_cruise - 60.0:
                self.set_phase("CRUISE")
                ap.alt.reset(theta)
                ap.spd_thr.reset(float(self.x[16]), thr_ff)
                self.h_ref = h
                self.path = WaypointPath([pos[:2].copy()] + [np.array(w) for w in P.waypoints])
        elif phase in ("CRUISE", "LOITER"):
            # reference ramps to the target (2 m/s) and the error seen by the
            # loop is limited, the usual "altitude-hold zone"
            self.h_ref += float(np.clip(P.h_cruise - self.h_ref, -2 * dt, 2 * dt))
            theta_c = ap.alt(float(np.clip(self.h_ref - h, -8.0, 8.0)), dt)
            u.throttle = ap.spd_thr(P.v_cruise - vf, dt, ff=thr_ff)
            if phase == "CRUISE" and self.path.done:
                self.set_phase("LOITER")
                self.orbit_prev, self.orbit_angle = None, 0.0
            elif phase == "LOITER" and self.orbit_angle > 2 * math.pi * P.loiter_laps:
                self.set_phase("DESCENT")
                self.flap_cmd = 15.0
                self.gear_down = True               # gear doubles as a speed brake
                self.events.append((self.t, "GEAR_DOWN", h, pos[0], pos[1]))
                ap.spd_pitch.reset(theta)
        elif phase == "DESCENT":
            theta_c = ap.spd_pitch(P.v_descent - vp, dt)
            u.throttle = 0.0
            if h < P.h_approach + 10.0:
                self.set_phase("APPROACH")
                ap.alt.reset(theta)
                ap.spd_thr.reset(float(self.x[16]), thr_ff)
        elif phase == "APPROACH":
            h_gs = (P.touchdown_x - pos[0]) * math.tan(P.glide_slope) + self.wheel_height
            on_gs = h >= h_gs - 2.0 and pos[0] < P.touchdown_x
            if not self.gear_down and h < 700:
                self.gear_down = True
                self.events.append((self.t, "GEAR_DOWN", h, pos[0], pos[1]))
            if on_gs and abs(pos[1]) < 300:
                if self.flap_cmd < 40:
                    self.flap_cmd = 40.0
                    self.events.append((self.t, "GLIDESLOPE", h, pos[0], pos[1]))
                h_c = h_gs
            else:
                h_c = P.h_approach
            theta_c = ap.alt(float(np.clip(h_c - h, -8.0, 8.0)), dt) + (-P.glide_slope if self.flap_cmd >= 40 else 0.0)
            v_c = P.v_approach if self.flap_cmd >= 40 else P.v_descent
            u.throttle = ap.spd_thr(v_c - vf, dt, ff=thr_ff)
            if h_wheel < 9.0 and pos[0] > P.touchdown_x - 400:
                self.set_phase("FLARE")
                self.fpa.reset(theta)
        elif phase == "FLARE":
            hdot_c = -(0.2 + max(h_wheel, 0.0) / 5.0)
            theta_c = self.fpa(hdot_c - hdot, dt)
            # hold-off: below 2.5 m the nose is raised towards +3 deg so that
            # the main wheels touch first; skipped while the aircraft balloons
            k = float(np.clip((2.5 - h_wheel) / 2.0, 0.0, 1.0))
            if k > 0 and hdot < 0.0:
                theta_c = max(theta_c, (1 - k) * theta + k * 3.0 * D2R)
            u.throttle = 0.0
            if self.p.last.get("N_gear", 0.0) > 0.3 * self.p.mass(x) * G:
                self.td_time = self.t
                self.events.append((self.t, "TOUCHDOWN", hdot, pos[0], pos[1]))
                self.set_phase("ROLLOUT")
        else:
            theta_c = theta
        u.de = ap.pitch(theta_c, theta, q_, qbar, de_ff=de_ff)
        self.theta_c = theta_c
        self.phi_c = phi_c
        return u

    # ------------------------------------------------------------------ run
    def run(self, t_max=12000.0, log_dt=0.1, verbose=True, stop_phase=None, log=None):
        log = log or Log()
        next_log = self.t
        self.theta_c = self.phi_c = 0.0
        t_print = 0.0
        while self.t < t_max and self.phase != "STOPPED" or (self.phase == "STOPPED" and self.t_phase < 3.0):
            h = -self.x[2]
            low = h - self.wheel_height < 40.0 or self.phase in ("ROTATE", "FLARE", "ROLLOUT")
            dt = 0.005 if low else 0.02
            wind_ned = self.wind.steady(h)
            gust = self.wind.step(h, max(self.p.last.get("Va", 0.0), 0.0), dt)
            u = self.control(dt)
            # flaps (3 deg/s) and gear (8 s cycle) actuation
            self.flap += float(np.clip(self.flap_cmd - self.flap, -3 * dt, 3 * dt))
            target = 1.0 if self.gear_down else 0.0
            self.gear_pos += float(np.clip(target - self.gear_pos, -dt / 8, dt / 8))
            u.flap_deg = self.flap
            self.x = self.p.step(self.x, u, wind_ned, gust, dt)
            self.t += dt
            self.t_phase += dt
            if self.t >= next_log - 1e-9:
                next_log += log_dt
                self._log(log, u, wind_ned)
            if verbose and self.t >= t_print:
                t_print += 300.0
                L = self.p.last
                print(f"t={self.t:7.1f} {self.phase:13s} h={-self.x[2]:7.1f} "
                      f"V={L['Va']:5.1f} EAS={eas(L['Va'], -self.x[2]):5.1f} "
                      f"n={self.x[0]:8.0f} e={self.x[1]:8.0f} fuel={self.x[18]:5.1f}", flush=True)
            if stop_phase and self.phase == stop_phase:
                self._stopped_log = log
                return None
            if not np.all(np.isfinite(self.x)):
                raise RuntimeError("state diverged")
        return log.arrays()

    def _log(self, log: Log, u: Controls, wind_ned):
        x, L = self.x, self.p.last
        phi, theta, psi = quat_to_euler(x[6:10])
        R = quat_to_dcm(x[6:10])
        vg = R @ x[3:6]
        h = -x[2]
        log.add(t=self.t, n=x[0], e=x[1], h=h, phi=phi, theta=theta, psi=psi,
                p=x[10], q=x[11], r=x[12], vn=vg[0], ve=vg[1], vd=vg[2],
                Va=L["Va"], eas=eas(L["Va"], h), alpha=L["alpha"], beta=L["beta"],
                CL=L["CL"], CD=L["CD"], thrust=L["thrust"], power=L["power"],
                de=x[13], da=x[14], dr=x[15], throttle=u.throttle, pwr=x[16],
                flap=self.flap, gear=self.gear_pos, brake=u.brake,
                fuel=x[18], mass=L["mass"], N_gear=L["N_gear"],
                theta_c=self.theta_c, phi_c=self.phi_c,
                wn=wind_ned[0], we=wind_ned[1], phase=PHASES.index(self.phase))
