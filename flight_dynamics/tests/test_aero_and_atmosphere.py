"""Fast checks of the aerodynamic database against hand formulas and the report."""
import json
import math
from pathlib import Path

import pytest

from male_uav.atmosphere import isa, density, eas_to_tas
from male_uav.aircraft import WING

DB = json.loads((Path(__file__).resolve().parents[1] / "results" / "aero_derivatives.json").read_text())


def test_isa_reference_points():
    T, p, rho, a = isa(0.0)
    assert T == pytest.approx(288.15)
    assert rho == pytest.approx(1.225, rel=1e-4)
    # 18,000 ft (5486.4 m): 0.6975 kg/m^3 in the standard tables
    assert density(5486.4) == pytest.approx(0.6975, rel=2e-3)
    # 70 KCAS at 18,000 ft is about 93 kt true
    assert eas_to_tas(70.0, 5486.4) / 70.0 == pytest.approx(1.325, rel=5e-3)


def test_wing_lift_slope_matches_helmbold():
    A = WING.span ** 2 / WING.area
    a0 = 2 * math.pi
    helmbold = math.pi * A / (1 + math.sqrt(1 + (math.pi * A / a0) ** 2))
    assert DB["vlm"]["CLa_wing"] == pytest.approx(helmbold, rel=0.04)


def test_aircraft_matches_report():
    rep, mod = DB["report"], DB["model"]
    assert mod["CLa"] == pytest.approx(rep["CLa"], rel=0.05)
    assert mod["CL0"] == pytest.approx(rep["CL0"], abs=0.03)
    assert DB["vlm"]["hn"] == pytest.approx(rep["hn"], abs=0.03)   # wing + tail, as in the report


def test_basic_stability_signs():
    m = DB["model"]
    assert m["Cma"] < 0          # pitch stiffness
    assert m["Cmq"] < 0          # pitch damping
    assert m["Cnb"] > 0          # weathercock stability
    assert m["Clp"] < 0          # roll damping
    assert m["Cnr"] < 0          # yaw damping
