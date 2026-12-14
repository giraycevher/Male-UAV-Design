"""Write the JSBSim / FlightGear flight model of the MALE UAV.

    python scripts/build_jsbsim_model.py          (from the flight_dynamics folder)

Output: flightgear/MaleUAV/MaleUAV.xml

Every number in the XML file comes from the Python model in ``male_uav``:

* mass, CG and inertia from ``aircraft.mass_items`` (report Table 18),
* the static aerodynamic tables CL(alpha, flap), CD(alpha, flap) and
  Cm(alpha, flap) are sampled from ``aerodynamics.Aerodynamics`` (VLM
  derivatives + report drag polar + stall blend),
* the damping and control derivatives are copied from
  ``results/aero_derivatives.json``,
* thrust uses the same actuator-disk propeller and engine lapse as
  ``propulsion.py``, written as JSBSim functions,
* the landing gear uses the same contact points, stiffness, damping and
  friction as ``dynamics.Plant``.

JSBSim then solves its own equations of motion (WGS-84 rotating Earth,
US 1976 atmosphere, its own gear and integrator), so a run of the same
mission in both models checks the Python equations of motion, the
integration and the gear model independently.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from male_uav.aircraft import (mass_items, mass_properties, S_REF, B_REF, C_REF,  # noqa: E402
                               PROP_X, PROP_DIAMETER, P_RATED_W, NOSE_GEAR_X,
                               MAIN_GEAR_X, MAIN_GEAR_TRACK, GEAR_AXIS_HEIGHT)
from male_uav.aerodynamics import Aerodynamics, GEAR_DCD  # noqa: E402
from male_uav.dynamics import Plant, ActuatorLimits  # noqa: E402
from male_uav import propulsion as prop  # noqa: E402

OUT = ROOT / "flightgear" / "MaleUAV" / "MaleUAV.xml"

KG2LB = 2.2046226218
N2LBF = 1.0 / 4.4482216153
RHO_SI = 515.378818           # slug/ft^3 -> kg/m^3
FPS = 0.3048                  # ft/s -> m/s
KGM2_2_SLUGFT2 = 0.7375621493

ALPHA_DEG = np.concatenate([[-180, -150, -120, -90, -70, -50, -40, -35],
                            np.arange(-30.0, 40.01, 0.5),
                            [45, 50, 60, 70, 90, 120, 150, 180]])
FLAP_DEG = np.arange(0.0, 40.01, 5.0)


def table2d(name_row, name_col, rows, cols, data, fmt="{:9.5f}"):
    lines = ["<table>",
             f'  <independentVar lookup="row">{name_row}</independentVar>',
             f'  <independentVar lookup="column">{name_col}</independentVar>',
             "  <tableData>",
             "            " + " ".join(f"{c:9.4f}" for c in cols)]
    for r, row in zip(rows, data):
        lines.append(f"  {r:9.5f} " + " ".join(fmt.format(v) for v in row))
    lines += ["  </tableData>", "</table>"]
    return "\n".join(lines)


def table1d(name, xs, ys, fmt="{:10.6f}"):
    lines = ["<table>", f"  <independentVar>{name}</independentVar>", "  <tableData>"]
    lines += [f"  {x:10.5f} {fmt.format(y)}" for x, y in zip(xs, ys)]
    lines += ["  </tableData>", "</table>"]
    return "\n".join(lines)


def indent(text, n):
    pad = " " * n
    return "\n".join(pad + ln if ln.strip() else ln for ln in text.splitlines())


def static_tables(aero: Aerodynamics):
    a = np.radians(ALPHA_DEG)
    cl = np.zeros((a.size, FLAP_DEG.size))
    cd = np.zeros_like(cl)
    cm = np.zeros_like(cl)
    for j, f in enumerate(FLAP_DEG):
        for i, ai in enumerate(a):
            c = aero.coefficients(ai, 0.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 0.0,
                                  flap_deg=float(f), gear_down=False)
            cl[i, j], cd[i, j], cm[i, j] = c.CL, c.CD, c.Cm
    return a, cl, cd, cm


def thrust_shape():
    """Actuator disk in similarity form.

    With v0 = (eta P / (2 rho A))^(1/3) and u = V / v0 the momentum equation
    k v (V + v)^2 = eta P becomes  v'(u + v')^2 = 1  (v' = v / v0), and the
    thrust is  T = (eta P / v0) g(u)  with  g(u) = v'(u + v') = 1 / (u + v').
    """
    us = np.concatenate([np.linspace(0, 2, 21), np.linspace(2.5, 10, 16),
                         np.linspace(12, 40, 15), [60, 100, 200]])
    g = []
    for u in us:
        v = 1.0
        for _ in range(60):
            f = v * (u + v) ** 2 - 1.0
            df = (u + v) ** 2 + 2 * v * (u + v)
            v = max(v - f / df, 1e-9)
        g.append(1.0 / (u + v))
    return us, np.array(g)


def fn(expr: str, name: str | None = None, description: str | None = None) -> str:
    head = f'<function name="{name}">' if name else "<function>"
    desc = f"\n  <description>{escape(description)}</description>" if description else ""
    return f"{head}{desc}\n{indent(expr.strip(), 2)}\n</function>"


def build() -> str:
    aero = Aerodynamics()
    m = aero.m
    mp_full = mass_properties(mass_items(True, 1.0))
    mp_empty = mass_properties(mass_items(True, 0.0))
    fuel_kg = mp_full.mass - mp_empty.mass
    cg = mp_full.cg
    plant = Plant()
    lim = ActuatorLimits()

    a, cl, cd, cm = static_tables(aero)
    us, g = thrust_shape()

    I = mp_empty.inertia * KGM2_2_SLUGFT2
    # JSBSim reads <ixz> as the off-diagonal term of the inertia matrix written
    # in its body axes, i.e. -integral(x z dm); the Python model stores the
    # same tensor, so the value is copied with its sign.
    ixx, iyy, izz, ixz = I[0, 0], I[1, 1], I[2, 2], I[0, 2]

    q = "aero/qbar-psf"
    S = "metrics/Sw-sqft"
    b = "metrics/bw-ft"
    c = "metrics/cbarw-ft"
    alpha = "aero/alpha-rad"
    beta = "aero/beta-rad"
    de = "fcs/elevator-pos-rad"
    da = "fcs/aileron-pos-rad"
    dr = "fcs/rudder-pos-rad"

    def lin_lat(prefix):
        return f"""<sum>
  <product><value>{m[prefix + 'b']:.6f}</value><property>{beta}</property></product>
  <product><value>{m[prefix + 'p']:.6f}</value><property>velocities/p-aero-rad_sec</property><property>aero/bi2vel</property></product>
  <product><value>{m[prefix + 'r']:.6f}</value><property>velocities/r-aero-rad_sec</property><property>aero/bi2vel</property></product>
  <product><value>{m[prefix + 'da']:.6f}</value><property>{da}</property></product>
  <product><value>{m[prefix + 'dr']:.6f}</value><property>{dr}</property></product>
</sum>"""

    coef_functions = "\n\n".join([
        fn(f"""<sum>
  {indent(table2d(alpha, 'fcs/flap-pos-deg', a, FLAP_DEG, cl), 2).strip()}
  <product><value>{m['CLq']:.6f}</value><property>velocities/q-aero-rad_sec</property><property>aero/ci2vel</property></product>
  <product><value>{m['CLad']:.6f}</value><property>aero/alphadot-rad_sec</property><property>aero/ci2vel</property></product>
  <product><value>{m['CLde']:.6f}</value><property>{de}</property></product>
</sum>""", "aero/coefficient/CL-total",
           "Lift coefficient: static CL(alpha, flap) incl. stall blend + pitch-rate, alpha-dot and elevator terms"),
        fn(f"""<sum>
  {indent(table2d(alpha, 'fcs/flap-pos-deg', a, FLAP_DEG, cd), 2).strip()}
  <product><value>{GEAR_DCD:.4f}</value><property>gear/gear-pos-norm</property></product>
  <product><value>0.30</value><property>{beta}</property><property>{beta}</property></product>
  <product><value>0.002</value><abs><property>{de}</property></abs></product>
  <product><value>0.002</value><sum><abs><property>{da}</property></abs><abs><property>{dr}</property></abs></sum></product>
</sum>""", "aero/coefficient/CD-total",
           "Drag coefficient: report polar CD(alpha, flap) with post-stall blend + gear, sideslip and control drag"),
        fn(f"""<sum>
  {indent(table2d(alpha, 'fcs/flap-pos-deg', a, FLAP_DEG, cm), 2).strip()}
  <product><value>{m['Cmq']:.6f}</value><property>velocities/q-aero-rad_sec</property><property>aero/ci2vel</property></product>
  <product><value>{m['Cmad']:.6f}</value><property>aero/alphadot-rad_sec</property><property>aero/ci2vel</property></product>
  <product><value>{m['Cmde']:.6f}</value><property>{de}</property></product>
</sum>""", "aero/coefficient/Cm-total", "Pitching moment coefficient about the CG"),
        fn(lin_lat("CY"), "aero/coefficient/CY-total", "Side force coefficient (stability axes)"),
        fn(lin_lat("Cl"), "aero/coefficient/Cl-stab", "Rolling moment coefficient (stability axes)"),
        fn(lin_lat("Cn"), "aero/coefficient/Cn-stab", "Yawing moment coefficient (stability axes)"),
    ])

    qS = f"<property>{q}</property><property>{S}</property>"
    ca, sa = f"<cos><property>{alpha}</property></cos>", f"<sin><property>{alpha}</property></sin>"
    axes = f"""
<axis name="X">
{indent(fn(f'''<product>{qS}
  <difference>
    <product><property>aero/coefficient/CL-total</property>{sa}</product>
    <product><property>aero/coefficient/CD-total</property>{ca}</product>
  </difference>
</product>''', 'aero/force/X', 'X = qS (CL sin a - CD cos a)'), 2)}
</axis>
<axis name="Y">
{indent(fn(f'<product>{qS}<property>aero/coefficient/CY-total</property></product>', 'aero/force/Y'), 2)}
</axis>
<axis name="Z">
{indent(fn(f'''<product>{qS}<value>-1</value>
  <sum>
    <product><property>aero/coefficient/CL-total</property>{ca}</product>
    <product><property>aero/coefficient/CD-total</property>{sa}</product>
  </sum>
</product>''', 'aero/force/Z', 'Z = -qS (CL cos a + CD sin a)'), 2)}
</axis>
<axis name="ROLL">
{indent(fn(f'''<product>{qS}<property>{b}</property>
  <difference>
    <product><property>aero/coefficient/Cl-stab</property>{ca}</product>
    <product><property>aero/coefficient/Cn-stab</property>{sa}</product>
  </difference>
</product>''', 'aero/moment/L', 'stability-axis Cl, Cn rotated to body axes'), 2)}
</axis>
<axis name="PITCH">
{indent(fn(f'<product>{qS}<property>{c}</property><property>aero/coefficient/Cm-total</property></product>', 'aero/moment/M'), 2)}
</axis>
<axis name="YAW">
{indent(fn(f'''<product>{qS}<property>{b}</property>
  <sum>
    <product><property>aero/coefficient/Cl-stab</property>{sa}</product>
    <product><property>aero/coefficient/Cn-stab</property>{ca}</product>
  </sum>
</product>''', 'aero/moment/N'), 2)}
</axis>"""

    # ---------------------------------------------------------------- gear
    zc = -(GEAR_AXIS_HEIGHT + plant.defl)          # unloaded contact, report frame
    nose, left = plant.gear[0], plant.gear[1]
    mu_r, mu_b, mu_s = plant.mu_roll, plant.mu_brake, plant.mu_side

    def contact(name, kind, x, y, z, k, cdamp, brake="NONE", steer=0.0, retract=1,
                static=mu_r + mu_b, dynamic=mu_s, rolling=mu_r):
        return f"""<contact type="{kind}" name="{name}">
  <location unit="M"><x>{x:.4f}</x><y>{y:.4f}</y><z>{z:.4f}</z></location>
  <static_friction>{static:.3f}</static_friction>
  <dynamic_friction>{dynamic:.3f}</dynamic_friction>
  <rolling_friction>{rolling:.3f}</rolling_friction>
  <spring_coeff unit="N/M">{k:.1f}</spring_coeff>
  <damping_coeff unit="N/M/SEC">{cdamp:.1f}</damping_coeff>
  <max_steer unit="DEG">{steer:.1f}</max_steer>
  <brake_group>{brake}</brake_group>
  <retractable>{retract}</retractable>
</contact>"""

    gear = "\n".join([
        contact("NOSE", "BOGEY", NOSE_GEAR_X, 0.0, zc, nose.k, nose.c, steer=30.0),
        contact("LEFT_MAIN", "BOGEY", MAIN_GEAR_X, -MAIN_GEAR_TRACK / 2, zc, left.k, left.c, "LEFT"),
        contact("RIGHT_MAIN", "BOGEY", MAIN_GEAR_X, MAIN_GEAR_TRACK / 2, zc, left.k, left.c, "RIGHT"),
        contact("TAIL_BUMPER", "STRUCTURE", 7.2, 0.0, -0.45, plant.tail_skid.k, plant.tail_skid.c,
                retract=0, static=0.4, dynamic=0.4, rolling=0.4),
    ])

    # ----------------------------------------------------------- systems
    def actuator(name, cmd, pos, lo, hi):
        return f"""<actuator name="{name}">
  <input>{cmd}</input>
  <lag>{1.0 / lim.tau:.3f}</lag>
  <rate_limit>{lim.rate:.5f}</rate_limit>
  <clipto><min>{lo:.5f}</min><max>{hi:.5f}</max></clipto>
  <output>{pos}</output>
</actuator>"""

    A_disk = prop.DISK_AREA
    fcs = f"""
<flight_control name="MALE UAV servos">
  <property value="0">fcs/elevator-cmd-rad</property>
  <property value="0">fcs/aileron-cmd-rad</property>
  <property value="0">fcs/rudder-cmd-rad</property>
  <property value="0">fcs/flap-cmd-deg</property>
  <property value="0">fcs/steer-cmd-rad</property>
  <property value="0">fcs/throttle-cmd-norm</property>
  <!-- Commands come from the Python autopilot (male_uav.mission) or from
       the FlightGear controls through the 'fcs/*-cmd-norm' channel below.
       Sign conventions are those of the Python model: elevator trailing
       edge down positive (nose down), aileron positive rolls right. -->
  <channel name="pilot inputs">
    <fcs_function name="fcs/elevator-cmd-rad-pilot">
      <function><sum><property>fcs/elevator-cmd-rad</property>
        <product><property>fcs/elevator-cmd-norm</property><value>0.2618</value></product>
        <product><property>fcs/pitch-trim-cmd-norm</property><value>0.2618</value></product></sum></function>
    </fcs_function>
    <fcs_function name="fcs/aileron-cmd-rad-pilot">
      <function><sum><property>fcs/aileron-cmd-rad</property>
        <product><property>fcs/aileron-cmd-norm</property><value>0.4363</value></product></sum></function>
    </fcs_function>
    <fcs_function name="fcs/rudder-cmd-rad-pilot">
      <function><sum><property>fcs/rudder-cmd-rad</property>
        <product><property>fcs/rudder-cmd-norm</property><value>-0.4363</value></product></sum></function>
    </fcs_function>
    <fcs_function name="fcs/flap-cmd-deg-pilot">
      <function><sum><property>fcs/flap-cmd-deg</property>
        <product><property>fcs/flap-cmd-norm</property><value>40</value></product></sum></function>
    </fcs_function>
    <fcs_function name="fcs/steer-cmd-deg-pilot">
      <function><sum><product><property>fcs/steer-cmd-rad</property><value>57.29578</value></product>
        <product><property>fcs/steer-cmd-norm</property><value>30</value></product></sum></function>
    </fcs_function>
  </channel>
  <channel name="servos">
{indent(actuator("elevator", "fcs/elevator-cmd-rad-pilot", "fcs/elevator-pos-rad", *lim.de), 4)}
{indent(actuator("aileron", "fcs/aileron-cmd-rad-pilot", "fcs/aileron-pos-rad", *lim.da), 4)}
{indent(actuator("rudder", "fcs/rudder-cmd-rad-pilot", "fcs/rudder-pos-rad", *lim.dr), 4)}
    <actuator name="flaps">
      <input>fcs/flap-cmd-deg-pilot</input>
      <rate_limit>3.0</rate_limit>
      <clipto><min>0</min><max>40</max></clipto>
      <output>fcs/flap-pos-deg</output>
    </actuator>
    <pure_gain name="fcs/flap-pos-norm">
      <input>fcs/flap-pos-deg</input><gain>0.025</gain>
    </pure_gain>
    <pure_gain name="gear-position">
      <input>gear/gear-cmd-norm</input><gain>1</gain>
      <output>gear/gear-pos-norm</output>
    </pure_gain>
    <pure_gain name="steering">
      <input>fcs/steer-cmd-deg-pilot</input><gain>1</gain>
      <clipto><min>-30</min><max>30</max></clipto>
      <output>fcs/steer-pos-deg[0]</output>
    </pure_gain>
  </channel>
</flight_control>

<system name="engine and propeller">
  <!-- Continental TSIO-360 class engine, 220 hp at sea level, Gagg and
       Farrar lapse P = P_SL (1.132 sigma - 0.132), first-order power lag
       tau = {lim.tau_engine} s, actuator-disk propeller D = {PROP_DIAMETER} m with
       profile efficiency {prop.ETA_PROF}.  Same equations as propulsion.py. -->
  <channel name="engine">
    <actuator name="propulsion/power-fraction">
      <input>fcs/throttle-cmd-norm</input>
      <lag>{1.0 / lim.tau_engine:.4f}</lag>
      <clipto><min>0</min><max>1</max></clipto>
    </actuator>
    <fcs_function name="propulsion/prop-rpm">
      <description>for the 3D model only (propeller animation)</description>
      <function><sum><value>900</value>
        <product><property>propulsion/power-fraction</property><value>1700</value></product></sum></function>
    </fcs_function>
    <fcs_function name="propulsion/shaft-power-W">
      <function><product>
        <max><property>propulsion/power-fraction</property><value>{prop.IDLE}</value></max>
        <value>{P_RATED_W:.1f}</value>
        <max><value>0</value><difference>
          <product><value>1.132</value><quotient><property>atmosphere/rho-slugs_ft3</property><value>0.0023768924</value></quotient></product>
          <value>0.132</value></difference></max>
      </product></function>
    </fcs_function>
    <fcs_function name="propulsion/v0-mps">
      <description>momentum velocity scale v0 = (eta P / (2 rho A))^(1/3)</description>
      <function><pow>
        <quotient>
          <product><value>{prop.ETA_PROF}</value><property>propulsion/shaft-power-W</property></product>
          <product><value>{2 * A_disk:.5f}</value><property>atmosphere/rho-slugs_ft3</property><value>{RHO_SI}</value></product>
        </quotient>
        <value>0.3333333333</value></pow></function>
    </fcs_function>
    <fcs_function name="propulsion/u-ratio">
      <function><quotient>
        <max><value>0</value><product><property>velocities/u-aero-fps</property><value>{FPS}</value></product></max>
        <max><property>propulsion/v0-mps</property><value>0.01</value></max>
      </quotient></function>
    </fcs_function>
    <fcs_function name="propulsion/thrust-N">
      <function><product>
        <quotient>
          <product><value>{prop.ETA_PROF}</value><property>propulsion/shaft-power-W</property></product>
          <max><property>propulsion/v0-mps</property><value>0.01</value></max>
        </quotient>
{indent(table1d('propulsion/u-ratio', us, g), 8)}
      </product></function>
    </fcs_function>
    <pure_gain name="thrust-lbs">
      <input>propulsion/thrust-N</input><gain>{N2LBF:.7f}</gain>
      <output>external_reactions/thrust/magnitude</output>
    </pure_gain>
    <fcs_function name="propulsion/fuel-flow-kgps">
      <function><product><value>{prop.BSFC:.6e}</value><property>propulsion/shaft-power-W</property></product></function>
    </fcs_function>
    <integrator name="propulsion/fuel-burned-kg">
      <input>propulsion/fuel-flow-kgps</input>
      <c1>1.0</c1>
    </integrator>
    <fcs_function name="fuel-remaining">
      <function><product><value>{KG2LB:.6f}</value>
        <max><value>0</value><difference><value>{fuel_kg:.3f}</value><property>propulsion/fuel-burned-kg</property></difference></max>
      </product></function>
      <output>propulsion/tank[0]/contents-lbs</output>
    </fcs_function>
  </channel>
</system>
"""

    xml = f"""<?xml version="1.0"?>
<!-- Generated by scripts/build_jsbsim_model.py from the Python flight model.
     Edit the Python model and run the script again instead of editing here. -->
<fdm_config name="MALE UAV" version="2.0" release="BETA"
            xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"
            xsi:noNamespaceSchemaLocation="http://jsbsim.sourceforge.net/JSBSim.xsd">

<fileheader>
  <author>Giray Cevher Eser</author>
  <description>MALE UAV (TOBB ETU MAK473 design), 1465 kg MTOW, 220 hp tractor</description>
  <note>Structural frame = report frame: x aft from the fuselage nose, y right, z up [m].</note>
</fileheader>

<metrics>
  <wingarea unit="M2">{S_REF:.3f}</wingarea>
  <wingspan unit="M">{B_REF:.3f}</wingspan>
  <chord unit="M">{C_REF:.4f}</chord>
  <htailarea unit="M2">2.91</htailarea>
  <htailarm unit="M">4.58</htailarm>
  <location name="AERORP" unit="M"><x>{cg[0]:.4f}</x><y>0</y><z>{cg[2]:.4f}</z></location>
  <location name="EYEPOINT" unit="M"><x>0.60</x><y>0</y><z>0.35</z></location>
  <location name="VRP" unit="M"><x>0</x><y>0</y><z>0</z></location>
</metrics>

<mass_balance>
  <ixx unit="SLUG*FT2">{ixx:.2f}</ixx>
  <iyy unit="SLUG*FT2">{iyy:.2f}</iyy>
  <izz unit="SLUG*FT2">{izz:.2f}</izz>
  <ixz unit="SLUG*FT2">{ixz:.2f}</ixz>
  <emptywt unit="KG">{mp_empty.mass:.2f}</emptywt>
  <location name="CG" unit="M"><x>{mp_empty.cg[0]:.4f}</x><y>0</y><z>{mp_empty.cg[2]:.4f}</z></location>
</mass_balance>

<ground_reactions>
{indent(gear, 2)}
</ground_reactions>

<propulsion>
  <tank type="FUEL">
    <location unit="M"><x>2.091</x><y>0</y><z>0.05</z></location>
    <capacity unit="KG">{fuel_kg:.2f}</capacity>
    <contents unit="KG">{fuel_kg:.2f}</contents>
  </tank>
</propulsion>

<external_reactions>
  <force name="thrust" frame="BODY">
    <location unit="M"><x>{PROP_X:.3f}</x><y>0</y><z>0</z></location>
    <direction><x>1</x><y>0</y><z>0</z></direction>
  </force>
</external_reactions>
{fcs}
<aerodynamics>
{indent(coef_functions, 2)}
{indent(axes, 2)}
</aerodynamics>

</fdm_config>
"""
    return xml


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(build())
    print(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size / 1024:.0f} kB)")


if __name__ == "__main__":
    main()
