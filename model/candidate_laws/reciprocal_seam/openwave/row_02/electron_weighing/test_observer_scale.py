from copy import deepcopy
import json
from math import sin
import numpy as np
import pytest
from scipy.linalg import expm
from . import dial, observer_scale as scale


def field_work(displacement, bias=0):
    flux = [bias] * 10
    for k in range(abs(displacement)):
        if displacement > 0:
            flux[k % 10] += 3
        else:
            flux[(-k - 1) % 10] -= 3
    return sum(f*f - bias*bias for f in flux) / 36


def test_native_field_differences_and_compensated_hand():
    for n in range(-43, 44):
        for bias in (-6, -3, 0, 3, 6):
            assert field_work(n, bias) == pytest.approx(scale.winding_field(n) + n*bias/6)
    for turns in (-9, 0, 3, 6):
        assert scale.echo_hand(turns) == pytest.approx(sin(turns/18), abs=1e-14)


def test_dense_pulses_mirror_and_signed_pointer():
    steps = 4
    n, packet = scale.ramp(steps)
    h = float(scale.H)
    field = np.array([field_work(k) for k in n])
    output = []
    for shift in (0, 1):
        mats = []
        for parity in (shift, 1-shift):
            matching = np.diag(((n[:-1] % 2) == parity).astype(float), k=1)
            mats.append(matching + matching.T)
        p = (n == 0).astype(complex)
        for j in range(steps):
            x = (j + .5)/steps
            angle = h*(3*x*x - 2*x**3)
            half = expm(.25j*angle*mats[0])
            p = np.exp(-1j*h*field)*(half @ expm(.5j*angle*mats[1]) @ half @ p)
        assert np.allclose(p, packet if shift == 0 else packet[::-1], atol=2e-15, rtol=0)
        released = p*np.exp(-1j*h*field)
        output.append(np.vdot(released[:-1], released[1:]).real)
    for turns in (3, 6):
        assert scale.response(n, packet, turns) == pytest.approx(sin(turns/18)*sum(output)/2, abs=1e-14)
        assert scale.response(n, packet, turns, marked=True) == 0


def test_public_pointer_and_retained_nulls():
    receipt = json.loads((scale.HERE/"observer_scale.json").read_bytes())
    display = dial.public_readout(receipt)
    assert display == {k:v["dial"] for k,v in receipt["panels"].items()}
    std = display["standard"]["mass"]
    held = display["held_smaller_force"]["mass"]
    assert max(std[0], held[0]) < min(std[1], held[1])
    assert std[1] < display["held_ramp_length"]["mass"][0] < display["held_wait"]["mass"][0]
    assert display["which_holder"]["status"] == "no finite mass resolved"
    previous_budget = sum(1 + len(p["readings"]) for p in receipt["panels"].values())
    assert previous_budget < receipt["max_settings"]
    with pytest.raises(ValueError, match="count budget"):
        dial.public_readout(dict(receipt, max_settings=previous_budget))
    with pytest.raises(ValueError, match="numerical allowance"):
        dial.public_readout(dict(receipt, numeric_allowance=0))
    counter = [[3,1,1]]*4
    neutral = [[1,1,3]]*4
    reversed_read = [{"dial": 0, "counts": [[1,2,2]]*4}]
    assert dial.reduce_dial(counter,reversed_read,.001,20)["status"] == "reversed"
    assert dial.reduce_dial(neutral,reversed_read,.001,20)["status"] == "unresolved reference"
    for bad in ([[3,1,1]]*3, [[1.5,2.5,1]]*4, [[True,3,1]]*4, [[2,2,2]]*4, [[-1,4,2]]*4):
        with pytest.raises(ValueError):
            dial.measured(bad,.001,20)


def test_complete_pointer_replays_and_mixed_counts():
    deposited = json.loads((scale.HERE/"observer_scale.json").read_bytes())
    arm64 = deepcopy(deposited)
    for setting in (0, 2):
        counts = arm64["panels"]["sudden"]["readings"][setting]["counts"]
        counts[0][2] += 1
        counts[3][0] -= 1
    assert dial.public_readout(arm64) == dial.public_readout(deposited)
    assert scale.matches_receipt(deposited, arm64)
    assert scale.matches_receipt(scale.build(), deposited)
    mixed = deepcopy(deposited)
    mixed["panels"]["sudden"]["readings"][0] = arm64["panels"]["sudden"]["readings"][0]
    assert not scale.matches_receipt(mixed, deposited)
    assert not scale.matches_receipt(mixed, arm64)
    assert not scale.matches_receipt(dict(arm64, shots=float(arm64["shots"])), deposited)
    altered = deepcopy(arm64)
    altered["panels"]["standard"]["dial"]["mass"][0] = 0
    assert not scale.matches_receipt(altered, deposited)
