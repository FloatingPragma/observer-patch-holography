"""Receiving patch controls on complete copied counters; no simulator imports."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

import pytest

from . import display


HERE = Path(__file__).resolve().parent


def stripped_tape():
    archive = json.loads((HERE/"flight.json").read_text(encoding="utf-8"))
    return dict(shots_per_panel=archive["shots_per_panel"],
                timer={k:archive["timer"][k] for k in ("arm_directions","counts_by_arm_direction")},
                plates={k:{field:p[field] for field in ("random_timer_booking","random_timer_counts")}
                        for k,p in archive["plates"].items()})


def returns(n, stay, cap=0):
    before = [[0]*6 for _ in range(4)]
    after = [[0]*6 for _ in range(4)]
    before[0][display.LAUNCH], before[0][0] = stay, n-cap-stay
    after[0][0] = cap
    return dict(before_cap=before,at_cap=after)


def test_disconnected_patch_uses_only_taped_counts_and_booking():
    tape = stripped_tape()
    output = subprocess.run([sys.executable,"-B","-S",str(HERE/"display.py"),"-"],
                            input=json.dumps(tape),text=True,capture_output=True,check=True)
    actual = json.loads(output.stdout)
    assert actual["status"] == "resolved"
    first,changed = [actual["plates"][key] for key in ("printed","changed_charged_exchange")]
    assert .998 < first["flight_inertia"][0] < 1 < first["flight_inertia"][1] < 1.002
    assert 1.995 < changed["flight_inertia"][0] < 2 < changed["flight_inertia"][1] < 2.005
    assert actual["neutral_duration"][0] < 1 < actual["neutral_duration"][1]
    archive = json.loads((HERE/"flight.json").read_text(encoding="utf-8"))
    for plate in archive["plates"].values():
        plate.update(rate=[17,17],inertia=[90,90],fixed_clock_rate=None,observations={})
    archive.update(clock={},uniform_probability_radius_upper=100,seed=-1)
    archive["timer"].update(mean_programmed_duration=[42,42],tail_probability_upper=1,cap_in_mean_durations=2)
    assert actual == display.decode(archive)
    # Arm labels and counters can travel together in a different order.
    for field in ("arm_directions","counts_by_arm_direction"):
        tape["timer"][field].reverse()
    assert display.decode(tape) == actual


def test_censored_charge_honors_all_recorded_branches_and_one_sided_limits():
    tape = stripped_tape()
    n = tape["shots_per_panel"]
    plate = tape["plates"]["printed"]
    def read(stay,cap=0):
        plate["random_timer_counts"] = returns(n,stay,cap)
        return display.decode(tape)["plates"]["printed"]
    null = read(n)
    assert null["status"] == "compatible with zero rate"
    assert null["hopping_rate"][0] == 0 and null["flight_inertia"][1] is None
    # Exact inverse-participation sum of the six source-projected path modes.
    saturated = read(round(2*n/9))
    assert saturated["status"] == "upper rate unresolved"
    assert saturated["hopping_rate"][1] is None and saturated["flight_inertia"][0] == 0
    undetected = read(0,n)
    assert undetected["status"] == "unresolved across all rates"
    assert undetected["flight_inertia"] == [0,None]
    assert read(0)["status"] == "incompatible free return"
    tape = stripped_tape()
    original = display.decode(tape)
    for p in tape["plates"].values():
        for phase in p["random_timer_counts"]:
            p["random_timer_counts"][phase].reverse()
        # A capped copy may have had any later uncapped terminal address.
        for row in p["random_timer_counts"]["at_cap"]:
            row.reverse()
    assert display.decode(tape) == original


def test_clock_zero_excess_and_disagreement_are_distinct():
    tape = stripped_tape()
    n = tape["shots_per_panel"]
    def clock(p):
        transfer = round(n*p)
        return dict(before_cap=[n-transfer,transfer],at_cap=[0,0])
    banks = tape["timer"]["counts_by_arm_direction"]
    banks[:] = [clock(0)]*len(banks)
    out = display.decode(tape)
    assert out["status"] == "unresolved reference clock"
    assert all(plate["status"]=="reference unavailable" for plate in out["plates"].values())
    banks[0] = clock(.8)
    assert display.decode(tape)["status"] == "incompatible neutral transfers"
    banks[0] = clock(.25)
    assert display.decode(tape)["status"] == "incompatible reciprocal clocks"


def test_rejects_mismatched_address_aperture_and_incomplete_tapes():
    source = stripped_tape()
    for change in (dict(area="wound"),dict(source=display.PATH[0]),dict(path=list(reversed(display.PATH)))):
        tape = deepcopy(source)
        tape["plates"]["printed"]["random_timer_booking"].update(change)
        with pytest.raises(ValueError,match="booking"):
            display.decode(tape)
    tape = deepcopy(source)
    tape["timer"]["arm_directions"][0] = tape["timer"]["arm_directions"][1]
    with pytest.raises(ValueError,match="directions"):
        display.decode(tape)
    for value in (True,-1,1.5):
        tape = deepcopy(source)
        tape["plates"]["printed"]["random_timer_counts"]["before_cap"][0][0] = value
        with pytest.raises(ValueError,match="integer"):
            display.decode(tape)
    tape = deepcopy(source)
    tape["plates"]["printed"]["random_timer_counts"]["at_cap"][0][0] += 1
    with pytest.raises(ValueError,match="trial count"):
        display.decode(tape)
    tape = deepcopy(source)
    del tape["plates"]["printed"]["random_timer_counts"]["before_cap"][0]
    with pytest.raises(ValueError,match="birth branches"):
        display.decode(tape)
