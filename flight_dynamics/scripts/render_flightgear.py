"""Play the JSBSim mission back in FlightGear and record it as MP4 and GIF.

    python scripts/compare_jsbsim.py        (flies the mission, writes results/jsbsim/mission_log.npz)
    python scripts/render_flightgear.py     (this script)

FlightGear runs with ``--fdm=null``: it does not fly anything itself.  Every
video frame the logged JSBSim state (position, attitude, control surfaces,
flaps, gear, power) is written into FlightGear's property tree over its
telnet interface, FlightGear draws the frame with its own scenery, sky and
lighting, and the frame is copied from the X display.  The mission frame is
anchored at the south end of runway 01 at Keflavik (BIKF), which is part of
the scenery that ships with FlightGear, so no download is needed.

Needs FlightGear 2020.3 or newer (``fgfs`` and ``fgelev`` on PATH or in
/usr/games) and an X display.  On a machine without a screen the script
starts ``Xvfb`` itself.  The video runs as a variable-speed time-lapse (real
time around take-off and landing, up to 100x in cruise); the HUD shows the
speed-up.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageGrab

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from male_uav.jsbsim_plant import LAT0, LON0, _radii  # noqa: E402
from male_uav.aircraft import Aircraft  # noqa: E402

RES = ROOT / "results"
PKG = ROOT / "flightgear" / "MaleUAV"
FT, KT = 0.3048, 0.514444
PHASE_NAMES = ["Take-off roll", "Rotation", "Initial climb", "Climb to 18,000 ft",
               "Cruise (70 KCAS)", "Loiter over target", "Descent", "Approach",
               "Flare", "Landing roll", "Stopped"]

# (sim time [s], speed-up), linear in between
VIDEO_SPEED = [(0, 1), (12, 1), (25, 2), (60, 4), (120, 60), (1260, 60), (1330, 10), (1400, 60),
               (3450, 60), (3540, 10), (3600, 100), (5700, 100), (5870, 30), (6100, 20),
               (6170, 4), (6205, 1.5), (6232, 1.5), (6240, 2.5), (1e5, 2.5)]
GIF_SPEED = [(0, 4), (12, 4), (25, 6), (60, 15), (120, 300), (1260, 300), (1330, 150),
             (1400, 400), (3450, 400), (3540, 150), (3600, 500), (5700, 500), (5870, 120),
             (6100, 70), (6170, 15), (6205, 5), (6232, 5), (6240, 8), (1e5, 8)]
# keys from T_LANDING_KEYS on were laid out for a touchdown at T_TD_REF and
# move with the actual touchdown time
T_TD_REF, T_LANDING_KEYS = 6230.0, 5600.0

# Camera shots: (sim time, kind, params)
#   chase: (azimuth from straight behind [deg, + to the right], distance [m],
#           camera elevation above the aircraft [deg]), FlightGear helicopter view
#   fixed: (north, east, height [m]) camera standing beside the runway, tower view
SHOTS = [
    (0, "chase", (150, 24, 6)),
    (4.5, "fixed", (215.0, -48.0, 2.2)),
    (19, "chase", (-25, 34, 8)),
    (60, "chase", (-35, 42, 12)),
    (300, "chase", (60, 48, 18)),
    (900, "chase", (140, 55, 14)),
    (1300, "chase", (-60, 46, 10)),
    (1700, "chase", (-100, 42, 25)),
    (2300, "chase", (30, 50, 12)),
    (2650, "chase", (0, 260, 30)),
    (3250, "chase", (-90, 45, 8)),
    (3540, "chase", (40, 40, 10)),
    (4600, "chase", (150, 55, 18)),
    (5600, "chase", (-20, 60, 12)),
    (6120, "chase", (-12, 40, 7)),
    (6196, "fixed", (395.0, -42.0, 1.8)),
    (6236, "chase", (-150, 28, 9)),
]
BLEND_S = 2.0          # video seconds to blend between two chase shots


def shift_keys(keys, dt):
    return [(k[0] + dt if T_LANDING_KEYS <= k[0] < 1e4 else k[0],) + tuple(k[1:]) for k in keys]


def timeline(speed_keys, t_end, fps):
    ks = np.array(speed_keys, float)
    ts, t = [], 0.0
    while t <= t_end:
        ts.append(t)
        t += np.interp(t, ks[:, 0], ks[:, 1]) / fps
    return np.array(ts)


def smoothstep(a, b, x):
    u = np.clip((x - a) / (b - a), 0.0, 1.0)
    return u * u * (3 - 2 * u)


# ------------------------------------------------------------- FlightGear
def find_exe(name):
    return shutil.which(name) or (f"/usr/games/{name}" if Path(f"/usr/games/{name}").exists() else None)


def fg_root():
    for p in (os.environ.get("FG_ROOT"), "/usr/share/games/flightgear", "/usr/share/flightgear"):
        if p and Path(p, "Airports").exists():
            return p
    raise SystemExit("FlightGear data not found: set FG_ROOT")


def terrain_elevation(lat, lon):
    """Ground elevation [m] at the given points, from FlightGear's own scenery."""
    root = fg_root()
    inp = "".join(f"{i} {lo:.8f} {la:.8f}\n" for i, (la, lo) in enumerate(zip(lat, lon)))
    out = subprocess.run([find_exe("fgelev"), "--fg-root", root, "--fg-scenery", f"{root}/Scenery"],
                         input=inp, capture_output=True, text=True).stdout   # exit code is 1 even on success
    elev = np.full(len(lat), np.nan)
    for line in out.splitlines():
        a, _, b = line.partition(":")
        if a.strip().isdigit() and b.strip():
            elev[int(a)] = float(b)
    if np.isnan(elev).any():
        raise RuntimeError("fgelev did not return every point")
    return elev


class FlightGear:
    def __init__(self, args):
        self.args = args
        self.procs = []
        disp = args.display or os.environ.get("DISPLAY")
        if not disp:
            disp = ":99"
            self.procs.append(subprocess.Popen(["Xvfb", disp, "-screen", "0", f"{args.width}x{args.height}x24"],
                                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                               start_new_session=True))
            time.sleep(2)
        self.display = disp
        if not args.no_launch:
            env = dict(os.environ, DISPLAY=disp)
            cmd = [find_exe("fgfs"), f"--aircraft-dir={PKG}", "--aircraft=MaleUAV", "--fdm=null",
                   "--airport=BIKF", "--runway=01", "--disable-terrasync", "--disable-real-weather-fetch",
                   "--disable-sound", "--disable-ai-traffic", "--disable-ai-models", "--disable-hud",
                   "--disable-splash-screen", f"--geometry={args.width}x{args.height}",
                   "--start-date-gmt=2026:07:10:13:30:00", "--prop:/sim/menubar/visibility=false",
                   f"--telnet={args.port}", f"--httpd={args.http_port}"]
            if shutil.which("dbus-run-session"):
                cmd = ["dbus-run-session", "--"] + cmd
            self.procs.append(subprocess.Popen(cmd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                               start_new_session=True))
        self._wait_ready()
        self.sock = socket.create_connection(("localhost", args.port))
        self.sock.sendall(b"data\r\n")

    def _wait_ready(self):
        url = f"http://localhost:{self.args.http_port}/json/sim/sceneryloaded"
        for _ in range(300):
            try:
                if json.loads(urllib.request.urlopen(url, timeout=2).read())["value"]:
                    time.sleep(20)         # let the start-up messages clear
                    return
            except Exception:
                pass
            time.sleep(1)
        raise RuntimeError("FlightGear did not start")

    def set(self, props: dict):
        self.sock.sendall("".join(f"set {k} {v}\r\n" for k, v in props.items()).encode())

    def grab(self):
        return ImageGrab.grab(xdisplay=self.display).convert("RGB")

    def close(self):
        import signal
        for p in reversed(self.procs):
            try:
                os.killpg(p.pid, signal.SIGTERM)       # FlightGear runs under dbus-run-session
            except ProcessLookupError:
                pass
            p.wait(timeout=30)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--width", type=int, default=1280)
    ap.add_argument("--height", type=int, default=720)
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--gif-fps", type=int, default=10)
    ap.add_argument("--gif-width", type=int, default=420)
    ap.add_argument("--port", type=int, default=5401, help="FlightGear telnet port")
    ap.add_argument("--max-frames", type=int, help="render only the first N frames (for testing)")
    ap.add_argument("--keep-frames", action="store_true", help="keep the captured JPEG frames")
    ap.add_argument("--http-port", type=int, default=5402, help="FlightGear httpd port")
    ap.add_argument("--display", help="X display FlightGear draws on (default: $DISPLAY, else Xvfb :99)")
    ap.add_argument("--no-launch", action="store_true", help="use a FlightGear that is already running")
    ap.add_argument("--settle", type=float, default=0.16, help="wait after each update [s]")
    ap.add_argument("--preview", type=float, nargs="*", help="only save stills at these sim times")
    args = ap.parse_args()

    L = {k: v.astype(float) for k, v in np.load(RES / "jsbsim" / "mission_log.npz").items()}
    events = json.loads((RES / "jsbsim" / "compare.json").read_text())["mission"]["jsbsim_events"]
    t_log = L["t"]
    t_td = next(e["t"] for e in events if e["event"] == "TOUCHDOWN")
    vspeed, gspeed = shift_keys(VIDEO_SPEED, t_td - T_TD_REF), shift_keys(GIF_SPEED, t_td - T_TD_REF)
    shots = shift_keys(SHOTS, t_td - T_TD_REF)

    # ---- geography: flat mission frame -> WGS-84 around the runway end
    rm, rn = _radii(LAT0)
    clat = math.cos(math.radians(LAT0))
    ac = Aircraft()
    r_vrp = np.array([ac.cg[0], 0.0, ac.cg[2]])     # CG -> nose (VRP) in body axes (x fwd, z down)

    def latlon(n, e):
        return LAT0 + np.degrees(n / rm), LON0 + np.degrees(e / (rn * clat))

    # ground under the track (every 2 s); the logged height is above a flat
    # field at the runway-end elevation, and near the ground it follows the
    # real terrain so the wheels stay on the sloping runway
    step = max(1, int(round(2.0 / (t_log[1] - t_log[0]))))
    tg = t_log[::step]
    la, lo = latlon(L["n"][::step], L["e"][::step])
    g_track = terrain_elevation(la, lo)
    g0 = float(terrain_elevation([LAT0], [LON0])[0])
    # finer samples along the runway for the ground roll
    on_rwy = L["h"] < 30.0
    tr = t_log[on_rwy][::5]
    la_r, lo_r = latlon(L["n"][on_rwy][::5], L["e"][on_rwy][::5])
    g_rwy = terrain_elevation(la_r, lo_r)
    tt = np.concatenate([tg, tr])
    order = np.argsort(tt)
    tt, gg = tt[order], np.concatenate([g_track, g_rwy])[order]
    clearance = L["h"][::step] + g0 - g_track
    print(f"runway end elevation {g0:.1f} m; lowest clearance above terrain while airborne "
          f"{clearance[L['h'][::step] > 30].min():.0f} m")

    psi_u = np.unwrap(L["psi"])

    def state(t):
        f = {k: float(np.interp(t, t_log, L[k])) for k in
             ("n", "e", "h", "phi", "theta", "de", "da", "dr", "flap", "gear", "pwr")}
        f["psi"] = float(np.interp(t, t_log, psi_u))
        w = float(1.0 - smoothstep(20.0, 200.0, f["h"]))
        base = g0 + w * (float(np.interp(t, tt, gg)) - g0)
        cph, sph = math.cos(f["phi"]), math.sin(f["phi"])
        cth, sth = math.cos(f["theta"]), math.sin(f["theta"])
        cps, sps = math.cos(f["psi"]), math.sin(f["psi"])
        R = np.array([[cth * cps, sph * sth * cps - cph * sps, cph * sth * cps + sph * sps],
                      [cth * sps, sph * sth * sps + cph * cps, cph * sth * sps - sph * cps],
                      [-sth, sph * cth, cph * cth]])
        d = R @ r_vrp
        f["lat"], f["lon"] = latlon(f["n"] + d[0], f["e"] + d[1])
        f["alt"] = base + f["h"] - d[2]
        return f

    def camera(k, t, frame_t):
        i = max(j for j in range(len(shots)) if shots[j][0] <= t)
        kind, p = shots[i][1], shots[i][2]
        if kind == "fixed":
            n, e, hc = p
            la_, lo_ = latlon(n, e)
            ground = float(np.interp(t, tt, gg))
            # zoom so that about 40 m around the aircraft fills the frame
            dist = math.dist((n, e, hc), (iv("n", t), iv("e", t), iv("h", t)))
            fov = float(np.clip(2 * math.degrees(math.atan(20.0 / max(dist, 1.0))), 5.0, 50.0))
            return {"/sim/current-view/view-number": 3, "/sim/tower/auto-position": "false",
                    "/sim/tower/latitude-deg": f"{la_:.8f}", "/sim/tower/longitude-deg": f"{lo_:.8f}",
                    "/sim/tower/altitude-ft": f"{(ground + hc) / FT:.2f}",
                    "/sim/current-view/field-of-view": f"{fov:.2f}"}
        p = np.array(p, float)
        if i > 0 and shots[i - 1][1] == "chase":
            t_shot = shots[i][0]
            k0 = int(np.searchsorted(frame_t, t_shot))
            u = smoothstep(0.0, BLEND_S * args.fps, k - k0)
            p = (1 - u) * np.array(shots[i - 1][2], float) + u * p
        fov = 50 if p[1] > 150 else 45
        return {"/sim/current-view/view-number": 1, "/sim/current-view/heading-offset-deg": f"{-p[0]:.2f}",
                "/sim/current-view/pitch-offset-deg": f"{p[2]:.2f}", "/sim/current-view/z-offset-m": f"{-p[1]:.1f}",
                "/sim/current-view/field-of-view": fov}

    # ---- HUD
    font = lambda s: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", s)
    fontb = lambda s: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", s)
    fmono = lambda s: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf", s)
    sc = args.height / 720.0
    F_big, F_med, F_small, F_mono = fontb(int(26 * sc)), font(int(19 * sc)), font(int(15 * sc)), fmono(int(18 * sc))
    n_all, e_all = L["n"], L["e"]
    mm_size = int(210 * sc)
    span = max(np.ptp(n_all), np.ptp(e_all)) * 1.08
    mm_c = np.array([(n_all.max() + n_all.min()) / 2, (e_all.max() + e_all.min()) / 2])

    def mm(n, e):
        return (mm_size / 2 + (e - mm_c[1]) / span * mm_size, mm_size / 2 - (n - mm_c[0]) / span * mm_size)

    track_full = [mm(n, e) for n, e in zip(n_all[::20], e_all[::20])]

    def iv(key, t):
        return float(np.interp(t, t_log, L[key]))

    h_rest = float(L["h"][0])          # CG height standing on the wheels

    def hud(img, t, speed):
        d = ImageDraw.Draw(img, "RGBA")
        ph = int(round(iv("phase", t))) if t < t_log[-1] else 10
        h, eas_ = max(iv("h", t) - h_rest, 0.0), iv("eas", t)
        vs = -iv("vd", t) / FT * 60
        hdg = (math.degrees(iv("psi", t)) + 360) % 360
        x0, y0 = int(18 * sc), int(16 * sc)
        d.rounded_rectangle([x0 - 8, y0 - 8, x0 + int(360 * sc), y0 + int(78 * sc)], 10, fill=(10, 14, 20, 150))
        d.text((x0, y0), PHASE_NAMES[ph], font=F_big, fill=(255, 255, 255))
        hh, rem = divmod(int(t), 3600)
        mi, ss = divmod(rem, 60)
        d.text((x0, y0 + int(38 * sc)), f"T+{hh:01d}:{mi:02d}:{ss:02d}   time-lapse x{speed:.0f}",
               font=F_med, fill=(200, 215, 230))
        gear = iv("gear", t)
        rows = [("HEIGHT", f"{h / FT:6,.0f} ft"), ("IAS", f"{eas_ / KT:7.0f} kt"),
                ("V/S", f"{vs:+7,.0f} fpm"), ("HDG", f"{hdg:7.0f} °"),
                ("BANK", f"{math.degrees(iv('phi', t)):+6.0f} °"),
                ("PITCH", f"{math.degrees(iv('theta', t)):+6.1f} °"),
                ("POWER", f"{100 * iv('pwr', t):6.0f} %"),
                ("FLAPS", f"{iv('flap', t):6.0f} °"),
                ("GEAR", "   DOWN" if gear > 0.97 else ("     UP" if gear < 0.03 else " MOVING")),
                ("FUEL", f"{iv('fuel', t):6.1f} kg used")]
        bx, by = img.width - int(280 * sc), int(16 * sc)
        d.rounded_rectangle([bx - 10, by - 8, img.width - int(14 * sc), by + int(24 * sc) * len(rows) + 4], 10,
                            fill=(10, 14, 20, 150))
        for k, (a, b) in enumerate(rows):
            d.text((bx, by + k * int(24 * sc)), f"{a:<7}{b}", font=F_mono, fill=(140, 255, 170))
        mx, my = int(18 * sc), img.height - mm_size - int(18 * sc)
        d.rounded_rectangle([mx - 6, my - 6, mx + mm_size + 6, my + mm_size + 6], 10, fill=(10, 14, 20, 150))
        d.line([(mx + a, my + b) for a, b in track_full], fill=(170, 180, 190, 160), width=max(1, int(2 * sc)))
        sel = t_log <= t
        nn, ee = n_all[sel][::20], e_all[sel][::20]
        if len(nn) > 1:
            d.line([(mx + a, my + b) for a, b in (mm(n_, e_) for n_, e_ in zip(nn, ee))],
                   fill=(255, 150, 40, 255), width=max(2, int(3 * sc)))
        ax_, ay_ = mm(iv("n", t), iv("e", t))
        r = int(5 * sc)
        d.ellipse([mx + ax_ - r, my + ay_ - r, mx + ax_ + r, my + ay_ + r], fill=(255, 60, 40, 255))
        d.text((mx + 6, my + 4), "Ground track (north up)", font=F_small, fill=(220, 220, 220))
        foot = "FlightGear 2020.3 scenery  ·  JSBSim flight model  ·  Keflavík (BIKF), runway 01"
        fw = d.textlength(foot, font=F_small)
        d.text((img.width - fw - int(18 * sc), img.height - int(28 * sc)), foot, font=F_small, fill=(235, 235, 235, 220))
        if t < 9.0:
            a = int(255 * (1 - smoothstep(6.5, 9.0, t)))
            msg = "MALE UAV  –  JSBSim flight model in FlightGear"
            sub = "MTOW 1464.5 kg  ·  span 23.5 m  ·  take-off to full stop, fully automatic"
            tw = d.textlength(msg, font=F_big)
            d.rounded_rectangle([img.width / 2 - tw / 2 - 20, img.height * 0.56 - 10,
                                 img.width / 2 + tw / 2 + 20, img.height * 0.56 + int(70 * sc)], 12,
                                fill=(10, 14, 20, int(0.6 * a)))
            d.text((img.width / 2 - tw / 2, img.height * 0.56), msg, font=F_big, fill=(255, 255, 255, a))
            sw = d.textlength(sub, font=F_med)
            d.text((img.width / 2 - sw / 2, img.height * 0.56 + int(38 * sc)), sub, font=F_med,
                   fill=(210, 220, 230, a))
        return img

    # ---- render
    fg = FlightGear(args)
    out_dir = RES / "media"
    out_dir.mkdir(parents=True, exist_ok=True)
    t_end = float(t_log[-1])
    tv = timeline(vspeed, t_end, args.fps)
    vk = np.array(vspeed, float)

    def draw(k, t):
        f = state(t)
        props = {
            "/position/latitude-deg": f"{f['lat']:.9f}", "/position/longitude-deg": f"{f['lon']:.9f}",
            "/position/altitude-ft": f"{f['alt'] / FT:.3f}",
            "/orientation/heading-deg": f"{math.degrees(f['psi']) % 360:.3f}",
            "/orientation/pitch-deg": f"{math.degrees(f['theta']):.3f}",
            "/orientation/roll-deg": f"{math.degrees(f['phi']):.3f}",
            "/fdm/jsbsim/fcs/elevator-pos-rad": f"{f['de']:.4f}",
            "/fdm/jsbsim/fcs/aileron-pos-rad": f"{f['da']:.4f}",
            "/fdm/jsbsim/fcs/rudder-pos-rad": f"{f['dr']:.4f}",
            "/fdm/jsbsim/fcs/flap-pos-deg": f"{f['flap']:.2f}",
            "/fdm/jsbsim/gear/gear-pos-norm": f"{f['gear']:.3f}",
            "/fdm/jsbsim/propulsion/prop-rpm": f"{900 + 1700 * f['pwr']:.0f}",
        }
        props.update(camera(k, t, tv))
        fg.set(props)
        time.sleep(args.settle)
        return hud(fg.grab(), t, float(np.interp(t, vk[:, 0], vk[:, 1])))

    try:
        if args.preview is not None:
            for tp in args.preview:
                k = int(np.searchsorted(tv, tp))
                draw(k, tp)                       # first frame after a jump settles the view
                time.sleep(1.0)
                draw(k, tp).save(out_dir / f"fg_preview_{int(tp)}.png")
                print("preview", tp)
            return
        # Frames go to disk first and are encoded after FlightGear has closed, so the
        # encoder does not compete with FlightGear for the CPU.
        frames_dir = out_dir / "_fg_frames"
        if frames_dir.exists():
            shutil.rmtree(frames_dir)
        frames_dir.mkdir()
        if args.max_frames:
            tv = tv[:args.max_frames]
        print(f"video: {len(tv)} frames, {len(tv) / args.fps:.1f} s")
        draw(0, 0.0)
        time.sleep(1.0)
        t0 = time.time()
        for k, t in enumerate(tv):
            draw(k, float(t)).save(frames_dir / f"{k:05d}.jpg", quality=93)
            if k % 300 == 0:
                print(f"frame {k}/{len(tv)}  t={t:.0f}  {time.time() - t0:.0f} s", flush=True)
        print(f"captured {len(tv)} frames in {time.time() - t0:.0f} s", flush=True)
    finally:
        fg.close()

    import imageio_ffmpeg
    ffmpeg = imageio_ffmpeg.get_ffmpeg_exe()
    mp4 = out_dir / "male_uav_flightgear.mp4"
    subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-framerate", str(args.fps),
                    "-i", str(frames_dir / "%05d.jpg"), "-c:v", "libx264", "-preset", "slow", "-crf", "29",
                    "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(mp4)], check=True)
    tg_ = timeline(gspeed, float(tv[-1]), args.gif_fps)
    sel = [int(np.argmin(np.abs(tv - t))) for t in tg_]
    lst = out_dir / "_fg_gif_list.txt"
    lst.write_text("".join(f"file '{frames_dir / f'{s:05d}.jpg'}'\nduration {1 / args.gif_fps:.4f}\n" for s in sel))
    gif = out_dir / "male_uav_flightgear.gif"
    subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-f", "concat", "-safe", "0",
                    "-i", str(lst), "-vf",
                    f"fps={args.gif_fps},scale={args.gif_width}:-2:flags=lanczos,split[a][b];"
                    "[a]palettegen=max_colors=96:stats_mode=diff[p];"
                    "[b][p]paletteuse=dither=bayer:bayer_scale=5:diff_mode=rectangle",
                    "-loop", "0", str(gif)], check=True)
    if not args.keep_frames:
        shutil.rmtree(frames_dir)
    lst.unlink()
    print(f"wrote {mp4.name} ({mp4.stat().st_size / 1e6:.1f} MB), {gif.name} ({gif.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
