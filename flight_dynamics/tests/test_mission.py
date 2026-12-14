"""Closed-loop checks.  The full mission takes about three minutes; it runs
only when RUN_SLOW=1 is set."""
import os

import numpy as np
import pytest

from male_uav.atmosphere import eas_to_tas
from male_uav.autopilot import tf_coefficients, design_gains
from male_uav.dynamics import Plant
from male_uav.mission import Mission, KT
from male_uav.trim import trim_level, linearise


def _mission():
    plant = Plant()
    h = 18000 * 0.3048
    tr = trim_level(plant, eas_to_tas(70 * KT, h), h)
    gains = design_gains(tf_coefficients(plant, tr, linearise(plant, tr)), tr.Va)
    return Mission(plant, gains)


def test_takeoff_and_initial_climb():
    m = _mission()
    m.run(t_max=200.0, verbose=False, stop_phase="CLIMB")
    ev = {e[1]: e for e in m.events}
    assert m.phase == "CLIMB"
    assert ev["ROTATE"][3] < 200.0              # lift-off well inside the runway
    assert "GEAR_UP" in ev and "FLAPS_UP" in ev
    assert abs(m.x[1]) < 2.0                     # stayed on the centreline


@pytest.mark.skipif(os.environ.get("RUN_SLOW") != "1", reason="set RUN_SLOW=1")
def test_full_mission_lands():
    m = _mission()
    m.run(t_max=12000.0, verbose=False)
    assert m.phase == "STOPPED"
    td = [e for e in m.events if e[1] == "TOUCHDOWN"][0]
    assert -td[2] < 1.5                          # sink rate at touch-down [m/s]
    assert 0.0 < td[3] < 1000.0                  # on the runway
    assert abs(m.x[1]) < 2.0
