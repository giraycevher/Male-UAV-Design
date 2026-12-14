"""Trim and linear modes at the design cruise point."""
import math

import numpy as np
import pytest

from male_uav.atmosphere import G0, eas_to_tas
from male_uav.dynamics import Plant
from male_uav.propulsion import fuel_flow
from male_uav.trim import trim_level, linearise, modes

KT = 0.514444


@pytest.fixture(scope="module")
def cruise():
    plant = Plant()
    tr = trim_level(plant, eas_to_tas(70 * KT, 18000 * 0.3048), 18000 * 0.3048)
    return plant, tr


def test_cruise_trim(cruise):
    plant, tr = cruise
    assert tr.residual < 1e-8
    assert -2.0 < math.degrees(tr.alpha) < 4.0
    assert 0.1 < tr.throttle < 0.8
    last = plant.last
    assert 22.0 < last["CL"] / last["CD"] < 35.0


def test_endurance_exceeds_requirement(cruise):
    plant, tr = cruise
    ff = fuel_flow(plant.last["power"])         # kg/h at cruise
    assert 311.84 / ff > 24.0


def test_phugoid_close_to_lanchester(cruise):
    plant, tr = cruise
    lin = linearise(plant, tr)
    lon = sorted([m for m in modes(lin["A_lon"]) if m["period"]], key=lambda m: m["wn"])
    lat = [m for m in modes(lin["A_lat"]) if m["period"]]
    phugoid, short_period = lon[0], lon[-1]
    T_lanchester = math.pi * math.sqrt(2) * tr.Va / G0
    assert phugoid["period"] == pytest.approx(T_lanchester, rel=0.25)
    assert short_period["zeta"] > 0.3
    assert min(m["zeta"] for m in lat) > 0.05          # Dutch roll damped
