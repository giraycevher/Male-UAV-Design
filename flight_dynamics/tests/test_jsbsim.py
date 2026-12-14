"""The JSBSim model in flightgear/MaleUAV must trim like the Python model."""
import math

import pytest

jsbsim = pytest.importorskip("jsbsim")

from male_uav import jsbsim_plant as jp  # noqa: E402
from male_uav.atmosphere import eas_to_tas  # noqa: E402
from male_uav.dynamics import Plant  # noqa: E402
from male_uav.trim import trim_level  # noqa: E402

KT = 0.514444
H = 18000 * 0.3048


@pytest.fixture(scope="module")
def trims():
    Va = eas_to_tas(70 * KT, H)
    plant = Plant()
    a = trim_level(plant, Va, H)
    fdm = jp.new_fdm(0.005)
    b = jp.trim_level(fdm, Va, H, guess=(a.alpha, a.de, a.throttle))
    return plant, a, b


def test_cruise_trim_matches_python(trims):
    plant, a, b = trims
    assert b["residual"] < 1e-4
    assert abs(math.degrees(b["alpha"] - a.alpha)) < 0.05
    assert abs(math.degrees(b["de"] - a.de)) < 0.05
    assert abs(b["throttle"] - a.throttle) < 0.005


def test_cruise_thrust_and_fuel_flow(trims):
    plant, a, b = trims
    assert b["thrust"] == pytest.approx(plant.last["thrust"], rel=0.01)
    assert b["fuel_flow"] == pytest.approx(8.12, abs=0.05)        # kg/h, Chapter 7.3
