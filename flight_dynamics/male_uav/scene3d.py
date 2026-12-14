"""MuJoCo scene: airfield, procedural farmland, sky and the aircraft."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter

from .visual_model import AircraftVisual

RUNWAY_LEN, RUNWAY_W = 1500.0, 30.0


def farmland_texture(path: Path, size=4096, km=64.0, seed=7):
    """Patchwork of fields, roads and a river, 'km' kilometres across."""
    rng = np.random.default_rng(seed)
    img = Image.new("RGB", (size, size), (96, 112, 70))
    d = ImageDraw.Draw(img)
    px = size / (km * 1000.0)                 # pixels per metre
    palette = [(112, 128, 72), (138, 140, 84), (160, 150, 98), (96, 118, 64), (124, 110, 76),
               (150, 132, 90), (88, 104, 60), (170, 160, 112), (104, 124, 80)]
    # irregular grid of fields (0.4 - 1.5 km)
    y = 0.0
    while y < size:
        h = rng.uniform(0.4, 1.4) * 1000 * px
        x = 0.0
        while x < size:
            w = rng.uniform(0.4, 1.6) * 1000 * px
            col = palette[rng.integers(len(palette))]
            j = rng.integers(-8, 8, 3)
            col = tuple(int(np.clip(c + k, 0, 255)) for c, k in zip(col, j))
            d.rectangle([x, y, x + w, y + h], fill=col)
            x += w
        y += h
    # forests and villages
    for _ in range(140):
        cx, cy = rng.uniform(0, size, 2)
        r = rng.uniform(0.2, 0.9) * 1000 * px
        d.ellipse([cx - r, cy - r * 0.7, cx + r, cy + r * 0.7], fill=(58, 78, 44))
    for _ in range(40):
        cx, cy = rng.uniform(0, size, 2)
        r = rng.uniform(0.15, 0.35) * 1000 * px
        d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=(150, 140, 128))
    # roads
    for _ in range(14):
        p = rng.uniform(0, size, 2)
        pts = [tuple(p)]
        ang = rng.uniform(0, 2 * math.pi)
        for _ in range(30):
            ang += rng.normal(0, 0.25)
            p = p + 400 * px * np.array([math.cos(ang), math.sin(ang)])
            pts.append(tuple(p))
        d.line(pts, fill=(176, 170, 160), width=max(2, int(12 * px)))
    # a river
    p = np.array([0.0, size * 0.62])
    pts = [tuple(p)]
    ang = -0.2
    while 0 <= p[0] <= size and 0 <= p[1] <= size:
        ang += rng.normal(0, 0.18)
        ang = np.clip(ang, -0.8, 0.8)
        p = p + 250 * px * np.array([math.cos(ang), math.sin(ang)])
        pts.append(tuple(p))
    d.line(pts, fill=(70, 100, 120), width=max(3, int(60 * px)))
    img = img.filter(ImageFilter.GaussianBlur(0.8))
    img.save(path)


def grass_texture(path: Path, size=512, seed=3):
    rng = np.random.default_rng(seed)
    base = np.array([92, 118, 62], float)
    n = rng.normal(0, 9, (size, size, 1)) + rng.normal(0, 5, (size, size, 3))
    a = np.clip(base + n, 0, 255).astype(np.uint8)
    Image.fromarray(a).filter(ImageFilter.GaussianBlur(0.6)).save(path)


def asphalt_texture(path: Path, size=256, seed=5):
    rng = np.random.default_rng(seed)
    v = np.clip(72 + rng.normal(0, 7, (size, size)), 0, 255)
    a = np.stack([v, v, v * 1.02], -1).astype(np.uint8)
    Image.fromarray(a).save(path)


def build_scene(tex_dir: Path, ground_center=(5000.0, -12000.0), ground_km=64.0,
                width=1280, height=720) -> tuple[str, AircraftVisual]:
    tex_dir.mkdir(parents=True, exist_ok=True)
    farm = tex_dir / "farmland.png"
    if not farm.exists():
        farmland_texture(farm, km=ground_km)
    grass = tex_dir / "grass.png"
    if not grass.exists():
        grass_texture(grass)
    asph = tex_dir / "asphalt.png"
    if not asph.exists():
        asphalt_texture(asph)
    vis = AircraftVisual()
    half = ground_km * 500.0
    gx, gy = ground_center
    # runway markings: threshold bars, numbers area, centre-line dashes
    marks = []
    for end, sgn in ((0.0, 1), (RUNWAY_LEN, -1)):
        for k in range(8):
            y = -12 + k * 3.4 + (0.4 if k >= 4 else 0)
            marks.append((end + sgn * 20, y, 15, 0.9))
        marks.append((end + sgn * 150, 6, 15, 1.2))
        marks.append((end + sgn * 150, -6, 15, 1.2))
    for x in np.arange(80, RUNWAY_LEN - 80, 50):
        marks.append((x, 0.0, 15, 0.45))
    mark_xml = "\n".join(
        f'<geom type="box" pos="{x:.1f} {y:.1f} 0.03" size="{l / 2:.2f} {w / 2:.2f} 0.01" '
        f'rgba="0.92 0.92 0.90 1" contype="0" conaffinity="0"/>' for x, y, l, w in marks)
    edge = "\n".join(
        f'<geom type="sphere" pos="{x:.0f} {s * 16.5:.1f} 0.15" size="0.18" '
        f'rgba="1 0.95 0.7 1" contype="0" conaffinity="0"/>'
        for x in np.arange(0, RUNWAY_LEN + 1, 60) for s in (-1, 1))
    # airfield buildings (west side of the runway, i.e. +y in NWU)
    bld = []
    rng = np.random.default_rng(11)
    for i, x in enumerate((420, 470, 520)):
        bld.append(f'<geom type="box" pos="{x} 120 6" size="20 15 6" rgba="0.72 0.73 0.74 1" contype="0" conaffinity="0"/>')
        bld.append(f'<geom type="cylinder" pos="{x} 120 12" size="15.5 20" euler="90 0 0" rgba="0.62 0.64 0.66 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="box" pos="470 75 0.04" size="110 25 0.04" rgba="0.48 0.48 0.47 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="box" pos="470 35 0.04" size="10 22 0.04" rgba="0.45 0.45 0.44 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="box" pos="640 110 10" size="4 4 10" rgba="0.80 0.78 0.74 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="box" pos="640 110 21.5" size="5.5 5.5 1.5" rgba="0.25 0.35 0.45 0.9" contype="0" conaffinity="0"/>')
    bld.append('<geom type="box" pos="700 130 4" size="25 12 4" rgba="0.76 0.70 0.62 1" contype="0" conaffinity="0"/>')
    # ground control station + antenna
    bld.append('<geom type="box" pos="360 70 1.5" size="3 1.3 1.5" rgba="0.55 0.58 0.45 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="cylinder" pos="352 70 4" size="0.15 4" rgba="0.6 0.6 0.6 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="ellipsoid" pos="352 70 8.5" size="1.2 1.2 0.4" rgba="0.9 0.9 0.9 1" contype="0" conaffinity="0"/>')
    # windsock pole
    bld.append('<geom type="cylinder" pos="900 -40 3" size="0.08 3" rgba="0.7 0.7 0.7 1" contype="0" conaffinity="0"/>')
    bld.append('<geom type="capsule" fromto="900 -40 5.8 900 -42.5 5.6" size="0.3" rgba="1 0.45 0.1 1" contype="0" conaffinity="0"/>')
    trees = []
    for _ in range(260):
        x = rng.uniform(-600, 2200)
        y = rng.uniform(-700, 700)
        if abs(y) < 160 or (300 < x < 800 and 0 < y < 200):
            continue
        h = rng.uniform(6, 13)
        trees.append(f'<geom type="cylinder" pos="{x:.0f} {y:.0f} {h * 0.3:.1f}" size="0.25 {h * 0.3:.1f}" '
                     f'rgba="0.35 0.26 0.18 1" contype="0" conaffinity="0"/>')
        trees.append(f'<geom type="ellipsoid" pos="{x:.0f} {y:.0f} {h * 0.7:.1f}" '
                     f'size="{h * 0.28:.1f} {h * 0.28:.1f} {h * 0.38:.1f}" '
                     f'rgba="{rng.uniform(0.18, 0.28):.2f} {rng.uniform(0.33, 0.42):.2f} 0.16 1" contype="0" conaffinity="0"/>')
    xml = f"""
<mujoco model="male_uav_mission">
  <compiler angle="degree"/>
  <option gravity="0 0 0" timestep="0.01"/>
  <statistic extent="200" center="0 0 0"/>
  <visual>
    <global offwidth="{width}" offheight="{height}" fovy="40"/>
    <quality shadowsize="4096" offsamples="4"/>
    <map znear="0.002" zfar="600" fogstart="40" fogend="260" haze="0.4"/>
    <rgba fog="0.72 0.80 0.88 1" haze="0.80 0.86 0.92 1"/>
    <headlight ambient="0.32 0.32 0.34" diffuse="0.25 0.25 0.25" specular="0.05 0.05 0.05"/>
  </visual>
  <asset>
    <texture name="sky" type="skybox" builtin="gradient" rgb1="0.42 0.62 0.86" rgb2="0.86 0.90 0.95" width="512" height="512"/>
    <texture name="farm" type="2d" file="{farm}"/>
    <texture name="grass" type="2d" file="{grass}"/>
    <texture name="asphalt" type="2d" file="{asph}"/>
    <material name="farm" texture="farm" texrepeat="1 1" specular="0" shininess="0" reflectance="0"/>
    <material name="grass" texture="grass" texrepeat="250 250" specular="0" shininess="0"/>
    <material name="asphalt" texture="asphalt" texrepeat="60 2" specular="0.05"/>
    <material name="paint" specular="0.35" shininess="0.45" reflectance="0.02"/>
    {vis.mjcf_assets()}
  </asset>
  <worldbody>
    <light name="sun" directional="true" pos="0 0 100" dir="-0.45 0.35 -0.82" diffuse="0.78 0.76 0.70"
           specular="0.25 0.25 0.25" castshadow="true"/>
    <body name="world_static" mocap="true">
      <geom name="farm" type="plane" pos="{gx:.0f} {gy:.0f} -0.30" size="{half:.0f} {half:.0f} 1" material="farm" contype="0" conaffinity="0"/>
      <geom name="grass" type="box" pos="800 0 -0.10" size="2000 1500 0.1" material="grass" contype="0" conaffinity="0"/>
      <geom name="runway" type="box" pos="{RUNWAY_LEN / 2:.0f} 0 0.0" size="{RUNWAY_LEN / 2 + 30:.0f} {RUNWAY_W / 2:.0f} 0.02" material="asphalt" contype="0" conaffinity="0"/>
      {mark_xml}
      {edge}
      {''.join(bld)}
      {''.join(trees)}
    </body>
    {vis.mjcf_bodies()}
  </worldbody>
</mujoco>
"""
    return xml, vis
