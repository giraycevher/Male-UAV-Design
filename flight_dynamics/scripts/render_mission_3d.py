"""Render the logged mission in 3D (MuJoCo) as an MP4 video and a README GIF.

    MUJOCO_GL=egl python -m scripts.render_mission_3d          (from flight_dynamics/)

The flight itself comes from ``results/mission_log.npz`` (run_mission.py);
MuJoCo is used only as a renderer: every frame the logged position,
attitude, control-surface deflections, flap angle and gear position are
written to mocap bodies.  The video runs as a variable-speed time-lapse
(real time around take-off and landing, up to 100x in cruise); the speed-up
factor is shown in the HUD.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
from pathlib import Path

os.environ.setdefault("MUJOCO_GL", "egl")

import imageio_ffmpeg
import mujoco
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from male_uav.scene3d import build_scene
from male_uav.visual_model import world_rotation

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
FT, KT = 0.3048, 0.514444
PHASE_NAMES = ["Take-off roll", "Rotation", "Initial climb", "Climb to 18,000 ft",
               "Cruise (70 KCAS)", "Loiter over target", "Descent", "Approach",
               "Flare", "Landing roll", "Stopped"]

# (sim time [s], speed-up)  -- linear in between
VIDEO_SPEED = [(0, 1), (12, 1), (25, 2), (60, 4), (120, 60), (1260, 60), (1330, 10), (1400, 60),
               (3450, 60), (3540, 10), (3600, 100), (5700, 100), (5870, 30), (6100, 20),
               (6170, 4), (6205, 1.5), (6232, 1.5), (6240, 2.5), (1e5, 2.5)]
GIF_SPEED = [(0, 4), (12, 4), (25, 6), (60, 15), (120, 300), (1260, 300), (1330, 150),
             (1400, 400), (3450, 400), (3540, 150), (3600, 500), (5700, 500), (5870, 120),
             (6100, 70), (6170, 15), (6205, 5), (6232, 5), (6240, 8), (1e5, 8)]


# The landing keys above were laid out for a touchdown at T_TD_REF; they are
# moved with the actual touchdown time so the cameras stay on the action.
T_TD_REF, T_LANDING_KEYS = 6230.0, 5600.0
LOITER_C = (-12000.0, 14000.0)        # loiter orbit centre, north / east [m] (MissionPlan.loiter)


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


class Shots:
    """Camera choreography.  Each shot: (t_start, kind, params).

    kind 'chase': params (azimuth relative to the heading [deg], distance [m],
    elevation [deg]); 0 deg = straight behind.  kind 'fixed': camera at a
    fixed world point looking at the aircraft.  Between consecutive chase
    shots the parameters blend over ``blend`` seconds of *video* time.
    """

    def __init__(self):
        self.keys = [
            (0, "chase", (155, 24, -7)),
            (4.5, "fixed", (215.0, -48.0, 2.2)),
            (19, "chase", (25, 34, -9)),
            (60, "chase", (35, 42, -12)),
            (300, "chase", (-60, 48, -18)),
            (900, "chase", (-140, 55, -14)),
            (1300, "chase", (60, 46, -10)),
            (1700, "chase", (100, 42, -25)),
            (2300, "chase", (-30, 50, -12)),
            (2650, "wide", (0, 0, 0)),
            (3250, "chase", (90, 45, -8)),
            (3540, "chase", (-40, 40, -10)),
            (4600, "chase", (-150, 55, -18)),
            (5600, "chase", (20, 60, -12)),
            (6120, "chase", (12, 40, -7)),
            (6196, "fixed", (395.0, -42.0, 1.8)),
            (6236, "chase", (150, 28, -9)),
        ]

    def at(self, t):
        i = max(k for k in range(len(self.keys)) if self.keys[k][0] <= t)
        return i, self.keys[i]


def heading_world(psi):
    return -np.degrees(psi)          # NED heading -> NWU yaw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--width", type=int, default=1280)
    ap.add_argument("--height", type=int, default=720)
    ap.add_argument("--fps", type=int, default=25)
    ap.add_argument("--gif-fps", type=int, default=10)
    ap.add_argument("--gif-out-width", type=int, default=480, help="width of the GIF itself")
    ap.add_argument("--gif-width", type=int, default=640)
    ap.add_argument("--preview", type=float, nargs="*", help="render stills at these sim times")
    ap.add_argument("--patch", type=float, nargs=2, metavar=("T0", "T1"),
                    help="re-render only sim times T0..T1 into the existing video")
    args = ap.parse_args()

    L = dict(np.load(RES / "mission_log.npz"))
    t_log = L["t"].astype(float)
    psi_u = np.unwrap(L["psi"].astype(float))
    events = json.loads((RES / "mission_events.json").read_text())

    W, H = args.width, args.height
    xml, vis = build_scene(ROOT / "results" / "media" / "_textures", ground_km=128.0, width=W, height=H)
    model = mujoco.MjModel.from_xml_string(xml)
    data = mujoco.MjData(model)
    rend = mujoco.Renderer(model, H, W, max_geom=12000)
    cam = mujoco.MjvCamera()
    cam.type = mujoco.mjtCamera.mjCAMERA_FREE
    ids = [model.body(f"b_{p.name}").mocapid[0] for p in vis.parts]
    shots = Shots()
    t_td = next(e["t"] for e in events["events"] if e["event"] == "TOUCHDOWN")
    global VIDEO_SPEED, GIF_SPEED
    VIDEO_SPEED = shift_keys(VIDEO_SPEED, t_td - T_TD_REF)
    GIF_SPEED = shift_keys(GIF_SPEED, t_td - T_TD_REF)
    shots.keys = shift_keys(shots.keys, t_td - T_TD_REF)
    # The wide shot over the loiter orbit starts once the aircraft is within
    # 4 km of the orbit centre and ends 280 s before the descent starts.
    ln, le = L["n"].astype(float), L["e"].astype(float)
    near_c = np.hypot(ln - LOITER_C[0], le - LOITER_C[1]) < 4000.0
    t_wide0 = float(t_log[np.argmax(near_c & (L["phase"] == 5))])
    t_desc = next(e["t"] for e in events["events"] if e["event"] == "DESCENT")
    shots.wide = (t_wide0, t_desc - 280.0)
    shots.keys = [(t_wide0, "wide", k[2]) if k[1] == "wide" else
                  ((shots.wide[1], k[1], k[2]) if k[0] == 3250 else k) for k in shots.keys]

    # trail (NWU) at 2 s resolution for the wide shots and the mini-map
    step = int(round(2.0 / (t_log[1] - t_log[0])))
    trail = np.stack([L["n"], -L["e"], L["h"]], -1)[::step]
    trail_t = t_log[::step]

    font = lambda s: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", s)
    fontb = lambda s: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", s)
    fmono = lambda s: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf", s)
    sc = H / 720.0
    F_big, F_med, F_small, F_mono = fontb(int(26 * sc)), font(int(19 * sc)), font(int(15 * sc)), fmono(int(18 * sc))

    # mini-map transform (north up, east right)
    n_all, e_all = L["n"].astype(float), L["e"].astype(float)
    mm_size = int(210 * sc)
    span = max(n_all.max() - n_all.min(), e_all.max() - e_all.min()) * 1.08
    mm_c = np.array([(n_all.max() + n_all.min()) / 2, (e_all.max() + e_all.min()) / 2])

    def mm(n, e):
        return (mm_size / 2 + (e - mm_c[1]) / span * mm_size, mm_size / 2 - (n - mm_c[0]) / span * mm_size)

    track_full = [mm(n, e) for n, e in zip(n_all[::20], e_all[::20])]

    def interp(key, t):
        return float(np.interp(t, t_log, L[key]))

    state_cam = {}

    def camera_for(t, pos, psi_deg):
        i, (t0, kind, prm) = shots.at(t)
        if kind == "fixed":
            p = np.array(prm)
            v = pos - p
            dist = float(np.linalg.norm(v))
            az = math.degrees(math.atan2(v[1], v[0]))
            el = math.degrees(math.asin(v[2] / dist))
            return pos, dist, az, el, kind
        if kind == "wide":
            # look down on the loiter orbit and the flown track
            w0, w1 = shots.wide
            a = smoothstep(w0, w0 + 120, t) * (1 - smoothstep(w1 - 120, w1, t))
            d = 45 + a * (9000 - 45)
            centre = np.array([LOITER_C[0], -LOITER_C[1], 5486.0])
            b = a ** 3                    # pull back first, then slide to the orbit centre
            look = pos * (1 - b) + centre * b
            return look, d, psi_deg + 90 - 40 * a, -12 - 48 * a, kind
        rel, d, el = prm
        # blend from the previous chase key
        if i > 0 and shots.keys[i - 1][1] == "chase":
            pr = shots.keys[i - 1][2]
            dur = min(80.0, max(4.0, 0.25 * (t0 - shots.keys[i - 1][0])))
            a = smoothstep(t0, t0 + dur, t)
            rel, d, el = (pr[0] + a * (rel - pr[0]), pr[1] + a * (d - pr[1]), pr[2] + a * (el - pr[2]))
        return pos, d, psi_deg + rel, el, kind

    def render(t):
        pos = np.array([interp("n", t), -interp("e", t), interp("h", t)])
        phi, theta = interp("phi", t), interp("theta", t)
        psi = float(np.interp(t, t_log, psi_u))
        R = world_rotation(phi, theta, psi)
        sig = dict(de=interp("de", t), da=interp("da", t), dr=interp("dr", t),
                   flap=interp("flap", t), gear=interp("gear", t), prop=0.0)
        for k, (p, q) in zip(ids, vis.poses(pos, R, sig)):
            data.mocap_pos[k] = p
            data.mocap_quat[k] = q
        # propeller: blades turn slowly on screen, the disc carries the blur
        pwr = interp("pwr", t)
        k_prop = [j for j, p in enumerate(vis.parts) if p.name == "prop"][0]
        ang = (t * 7.0) % (2 * math.pi) if pwr > 0.01 or interp("eas", t) > 3 else 0.4
        from male_uav.visual_model import _rot, mat2quat
        Rp = R @ _rot(np.array([1.0, 0, 0]), ang)
        data.mocap_quat[ids[k_prop]] = mat2quat(Rp)
        mujoco.mj_forward(model, data)
        look, dist, az, el, kind = camera_for(t, pos, heading_world(psi))
        cam.lookat[:] = look
        cam.distance = dist
        cam.azimuth = az
        cam.elevation = el
        # depth range, fog and shadow volume follow the camera; the near plane
        # stays in front of the aircraft and above the ground below the camera
        ext = max(25.0, 0.9 * dist)
        fwd = np.array([math.cos(math.radians(el)) * math.cos(math.radians(az)),
                        math.cos(math.radians(el)) * math.sin(math.radians(az)),
                        math.sin(math.radians(el))])
        cam_h = float(look[2] - dist * fwd[2])
        near = 0.5 if kind == "fixed" else min(0.3 * min(dist, 3000.0), 0.5 * max(cam_h, 1.0))
        model.stat.extent = ext
        model.vis.map.znear = max(0.25, near) / ext
        model.vis.map.zfar = 250000.0 / ext
        model.vis.map.fogstart = (6000.0 + 0.5 * pos[2]) / ext
        model.vis.map.fogend = (30000.0 + 1.0 * pos[2]) / ext
        # fixed (spotter) cameras zoom so the aircraft keeps a similar size
        model.vis.global_.fovy = (float(np.clip(2 * math.degrees(math.atan(16.0 / dist)), 6.0, 40.0))
                                  if kind == "fixed" else 40.0)
        rend.update_scene(data, cam)
        scn = rend.scene
        # long telephoto shots show shadow-map aliasing on the trees
        scn.flags[mujoco.mjtRndFlag.mjRND_SHADOW] = kind != "fixed"
        if kind == "wide":
            width = max(0.2, dist * 0.0022)
            sel = np.nonzero((trail_t <= t) & (trail_t > 1200.0))[0][::2]
            for a_, b_ in zip(sel[:-1], sel[1:]):
                if scn.ngeom >= scn.maxgeom - 2:
                    break
                g = scn.geoms[scn.ngeom]
                mujoco.mjv_initGeom(g, mujoco.mjtGeom.mjGEOM_CAPSULE, np.zeros(3), np.zeros(3),
                                    np.zeros(9), np.array([1.0, 0.55, 0.1, 0.9], np.float32))
                mujoco.mjv_connector(g, mujoco.mjtGeom.mjGEOM_CAPSULE, width, trail[a_], trail[b_])
                scn.ngeom += 1
            # marker above the aircraft so it can be found from far away
            g = scn.geoms[scn.ngeom]
            mujoco.mjv_initGeom(g, mujoco.mjtGeom.mjGEOM_SPHERE, np.array([dist * 0.005, 0, 0]),
                                pos, np.eye(3).ravel(), np.array([1.0, 0.2, 0.1, 1.0], np.float32))
            scn.ngeom += 1
        img = Image.fromarray(rend.render())
        return hud(img, t)

    def hud(img, t):
        d = ImageDraw.Draw(img, "RGBA")
        ph = int(round(np.interp(t, t_log, L["phase"]))) if t < t_log[-1] else 10
        i = int(np.searchsorted(t_log, t))
        i = min(i, len(t_log) - 1)
        h, eas_ = interp("h", t), interp("eas", t)
        vs = -interp("vd", t) / FT * 60
        hdg = (math.degrees(interp("psi", t)) + 360) % 360
        x0, y0 = int(18 * sc), int(16 * sc)
        d.rounded_rectangle([x0 - 8, y0 - 8, x0 + int(330 * sc), y0 + int(78 * sc)], 10, fill=(10, 14, 20, 150))
        d.text((x0, y0), PHASE_NAMES[ph], font=F_big, fill=(255, 255, 255))
        hh, rem = divmod(int(t), 3600)
        mi, ss = divmod(rem, 60)
        spd = float(np.interp(t, *zip(*VIDEO_SPEED)))
        d.text((x0, y0 + int(38 * sc)), f"T+{hh:01d}:{mi:02d}:{ss:02d}   time-lapse x{spd:.0f}",
               font=F_med, fill=(200, 215, 230))
        # right-hand instrument block
        rows = [("ALT", f"{h / FT:7,.0f} ft"), ("IAS", f"{eas_ / KT:7.0f} kt"),
                ("V/S", f"{vs:+7,.0f} fpm"), ("HDG", f"{hdg:7.0f} °"),
                ("BANK", f"{math.degrees(interp('phi', t)):+6.0f} °"),
                ("PITCH", f"{math.degrees(interp('theta', t)):+6.1f} °"),
                ("POWER", f"{100 * interp('pwr', t):6.0f} %"),
                ("FLAPS", f"{interp('flap', t):6.0f} °"),
                ("GEAR", "   DOWN" if interp("gear", t) > 0.97 else ("     UP" if interp("gear", t) < 0.03 else " MOVING")),
                ("FUEL", f"{interp('fuel', t):6.1f} kg used")]
        bx = img.width - int(260 * sc)
        by = int(16 * sc)
        d.rounded_rectangle([bx - 10, by - 8, img.width - int(14 * sc), by + int(24 * sc) * len(rows) + 4], 10,
                            fill=(10, 14, 20, 150))
        for k, (a, b) in enumerate(rows):
            d.text((bx, by + k * int(24 * sc)), f"{a:<6}{b}", font=F_mono, fill=(140, 255, 170))
        # mini-map
        mx, my = int(18 * sc), img.height - mm_size - int(18 * sc)
        d.rounded_rectangle([mx - 6, my - 6, mx + mm_size + 6, my + mm_size + 6], 10, fill=(10, 14, 20, 150))
        pts = [(mx + a, my + b) for a, b in track_full]
        d.line(pts, fill=(170, 180, 190, 160), width=max(1, int(2 * sc)))
        sel = t_log <= t
        nn, ee = n_all[sel][::20], e_all[sel][::20]
        if len(nn) > 1:
            d.line([(mx + a, my + b) for a, b in (mm(n_, e_) for n_, e_ in zip(nn, ee))],
                   fill=(255, 150, 40, 255), width=max(2, int(3 * sc)))
        ax_, ay_ = mm(interp("n", t), interp("e", t))
        r = int(5 * sc)
        d.ellipse([mx + ax_ - r, my + ay_ - r, mx + ax_ + r, my + ay_ + r], fill=(255, 60, 40, 255))
        rx0, ry0 = mm(0, 0)
        rx1, ry1 = mm(1500, 0)
        d.line([(mx + rx0, my + ry0), (mx + rx1, my + ry1)], fill=(255, 255, 255), width=max(2, int(3 * sc)))
        d.text((mx + 6, my + 4), "Ground track (north up)", font=F_small, fill=(220, 220, 220))
        # title for the first seconds
        if t < 9.0:
            a = int(255 * (1 - smoothstep(6.5, 9.0, t)))
            msg = "MALE UAV  –  6-DoF flight simulation with autopilot"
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

    out_dir = RES / "media"
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.preview:
        for tp in args.preview:
            render(tp).save(out_dir / f"preview_{int(tp)}.png")
            print("preview", tp)
        return

    t_end = float(t_log[-1])
    tv = timeline(VIDEO_SPEED, t_end, args.fps)
    print(f"video: {len(tv)} frames, {len(tv) / args.fps:.1f} s")
    frames_dir = out_dir / "_frames"
    mp4 = out_dir / "male_uav_mission.mp4"
    import imageio.v2 as iio

    def video_writer(path):
        return iio.get_writer(path, fps=args.fps, codec="libx264", quality=None,
                              ffmpeg_params=["-crf", "22", "-preset", "slow", "-movflags", "+faststart"])

    gw = args.gif_width
    gh = int(round(gw * H / W / 2) * 2)
    if args.patch:
        # re-render only the frames between two sim times and splice them into
        # the existing video (the timeline does not depend on the cameras)
        t0, t1 = args.patch
        tmp = out_dir / "_patched.mp4"
        reader = iio.get_reader(mp4)
        writer = video_writer(tmp)
        for k, (t, old) in enumerate(zip(tv, reader)):
            if t0 <= t <= t1:
                img = render(float(t))
                img.resize((gw, gh), Image.LANCZOS).save(frames_dir / f"{k:05d}.png")
                writer.append_data(np.asarray(img))
            else:
                writer.append_data(old)
        reader.close()
        writer.close()
        tmp.replace(mp4)
    else:
        if frames_dir.exists():
            shutil.rmtree(frames_dir)
        frames_dir.mkdir()
        writer = video_writer(mp4)
        for k, t in enumerate(tv):
            img = render(float(t))
            writer.append_data(np.asarray(img))
            img.resize((gw, gh), Image.LANCZOS).save(frames_dir / f"{k:05d}.png")
            if k % 250 == 0:
                print(f"frame {k}/{len(tv)}  t={t:.0f}", flush=True)
        writer.close()

    # GIF: faster timeline, nearest rendered frame
    tg = timeline(GIF_SPEED, t_end, args.gif_fps)
    sel = [int(np.argmin(np.abs(tv - t))) for t in tg]
    print(f"gif: {len(tg)} frames, {len(tg) / args.gif_fps:.1f} s")
    lst = out_dir / "_gif_list.txt"
    lst.write_text("".join(f"file '{frames_dir / f'{s:05d}.png'}'\nduration {1 / args.gif_fps:.4f}\n" for s in sel))
    gif = out_dir / "male_uav_mission.gif"
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), "-y", "-loglevel", "error", "-f", "concat", "-safe", "0",
                    "-i", str(lst),
                    "-vf", f"fps={args.gif_fps},scale={args.gif_out_width}:-2:flags=lanczos,split[a][b];[a]palettegen=max_colors=128:stats_mode=diff[p];"
                           "[b][p]paletteuse=dither=bayer:bayer_scale=5:diff_mode=rectangle",
                    "-loop", "0", str(gif)], check=True)
    print("gif size", gif.stat().st_size / 1e6, "MB")

if __name__ == "__main__":
    main()
