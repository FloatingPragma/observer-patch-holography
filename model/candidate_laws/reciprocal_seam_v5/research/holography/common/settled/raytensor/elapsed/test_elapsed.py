"""Check the replay against the infinite waiting laws and the observer inversion."""

from functools import cache
import json
import os

from flint import acb, arb
import numpy as np
import pytest

from .....seeded_replay import check_draws
from ..centred import curvature
from . import experiment as e, hand, reader, tangents


@cache
def record():
    return json.loads(e.OUTPUT.read_bytes())


def test_reproduction():
    data = e.experiment(os.environ.get("OPH_LDC_ROOT"))
    assert data["opening"] == record()["opening"]
    for key, counts in data["hits"].items():
        assert counts == record()["hits"][key], key
    assert data == record()


def geometry(drive):
    """Rest tangent at the displaced setting. Keep this out of both detectors."""
    b, s, z = arb(2)/5, arb(3).sqrt()/2, 4/(3*arb.pi())
    t = (drive*b**2/14)**2
    q = .5 - z*s*drive*b**2/(28*(1+t))
    dq = -z*s*drive*b*(1-t)/(14*(1+t)**2)
    return 2*q, 2*dq**2/(q*(1-q)), 1+t


def drives():
    yield "vacuum", arb(0)
    for name, gain in (("unit", arb(1)), ("common", arb(7)/128)):
        yield name + "+", gain**2/36
        yield name + "-", -gain**2/36


def infinite():
    # The electric two-place pulse, dropping its common phase.
    k, h = arb.pi()/4, arb(1)/216
    w = (k*k+h*h).sqrt()
    l = (k*w.sin()/w)**2
    phase = 2*(h*w.tan()/w).atan()
    advance = acb(0, 2*h).exp()
    delay = [acb(0, phase).exp()*advance**j for j in (84, 254)]

    def hit(z):
        return [2*l*(1-l)*(1+(x*z).real) for x in delay]

    # Sum all admissions, confirmations and first returns, without a cap.
    pair = (7*advance/(32-25*advance))**4
    yield "single", [l]
    yield "empty", hit(1)
    yield "pair", hit(pair)
    yield "marked", hit(0)
    for name, drive in drives():
        q2, _, cost = geometry(drive)
        for tag, c in (("serial", cost/2), ("first", arb(1))):
            if tag == "first" and name.startswith("common"):
                continue
            d = 3*q2/16
            slot = c*pair/(1-(1-c)*pair)
            tick = 1 - (1-slot)/(1-(1-d)*slot).sqrt()
            yield f"{tag}/{name}/slot", hit(slot)
            yield f"{tag}/{name}/tick", hit(tick)
            yield f"{tag}/{name}/held", hit(tick**2)


def test_sampling_centres_and_charges():
    # Audit the rounded probabilities, including their truncation and
    # floating point errors, against a separate all-length calculation.
    exact = dict(infinite())
    table = dict(e.banks(e.predictions()))
    assert exact.keys() == table.keys() == record()["hits"].keys()
    for key, probs in table.items():
        for p, q in zip(probs, exact[key], strict=True):
            assert abs(round(p, 11) - q) < arb("2e-11"), key
    res = reader.read(record()["hits"], e.N)
    for name, drive in drives():
        q2, _, cost = geometry(drive)
        c, d, _ = res["serial/" + name]
        assert c.overlaps(cost/2) and d.overlaps(3*q2/16)


def test_rate_and_control():
    rates = reader.rates(record())
    for name, drive in list(drives())[1:]:
        mark, gap, cost = geometry(drive)
        serial = rates["serial/" + name]
        assert serial.overlaps(mark*cost**2)
        assert serial.rad() < 5e-8
        if name.startswith("unit"):
            timed = rates["first/" + name]
            assert timed.overlaps(mark)
            assert serial > mark and timed < serial and timed > mark-gap
        else:
            assert serial.overlaps(mark) and serial.overlaps(mark-gap)
    even = (rates["serial/unit+"] + rates["serial/unit-"])/2 - 1
    assert even > 1.5e-7 and even < 2.5e-7


@pytest.mark.parametrize("target,other,error", [
    ("empty", "marked", "reference delays"),
    ("marked", "empty", "Intermediate charge"),
    ("serial/unit+/held", "serial/unit-/held", "two-tick"),
    ("serial/unit+/slot", "serial/unit-/tick", "renewal"),
])
def test_bad_banks(target, other, error):
    hits = record()["hits"].copy()
    hits[target] = hits[other]
    with pytest.raises(ValueError, match=error):
        reader.read(hits, e.N)


def test_common_event_on_six_cuts():
    # Only the charge frequencies and the uncentred pilot marks enter the forecast.
    rates = reader.rates(record())
    plus, minus = rates["serial/common+"], rates["serial/common-"]
    predicted = tangents.forecast(plus, minus, tangents.pilot_counts())
    assert len(predicted) == 6
    _, rest_gap, _ = geometry(dict(drives())["common+"])
    normals = curvature.instruments()
    common = float(e.reader.equal.D)
    bits = []
    for (n, b), word in zip(normals, e.reader.panel.settings(), strict=True):
        if n[2] != 0:
            continue
        assert 5*b[1] == 4
        p = e.reader.source(word, "sharp", e.SETTING, common, central=True)
        bits.append(p)
        key = tuple(map(str, n))
        lam = n.dot(curvature.p)**2
        assert lam == b.dot(b)
        assert predicted[key].overlaps(rest_gap*arb(int(lam.p))/int(lam.q))
    assert len(bits) == 6 and max(bits)-min(bits) < 2e-14
    rest, right, left, up, down, _ = predicted.values()
    assert right > up and up.overlaps(down) and down > rest and rest > left > 0
    # Replacing the journal by a shared copy erases the ordering.
    pilots = list(tangents.pilot_counts())
    copied = tangents.forecast(plus, minus, [(k, pilots[0][1]) for k, _ in pilots])
    assert all(not g.overlaps(bad) for g, bad in zip((right, left), list(copied.values())[1:3]))
    with pytest.raises(ValueError, match="branch"):
        tangents.forecast(arb(1), arb(3), pilots)


def test_mean_from_receipts():
    measured = json.loads(hand.OUTPUT.read_bytes())
    fresh = hand.experiment(os.environ.get("OPH_LDC_ROOT"))
    check_draws(measured, fresh, "fdf3b82f2acdc630cada6d41d3bc6f6eef49d3cab890b2bfdb652b36a4cff32f")
    check_mean(measured)
    check_mean(fresh)


def check_mean(measured):
    step = arb(1)/108
    assert hand.phase(measured).overlaps(step)
    duration, estimates = hand.rates(measured)
    original = reader.rates(record())
    for (name, p), (label, drive) in zip(e.settings(), drives(), strict=True):
        assert label == name
        if name.startswith("common"):
            continue
        q2, _, cost = geometry(drive)
        expectation = 4/((arb(7)/32)*(cost/2)*(3*q2/16).sqrt())
        probs = hand.distribution(p)
        direct = np.cumsum(e.stops(*e.chances(p))["tick"])[1:]
        assert max(abs(direct-np.cumsum(probs))) < 1/hand.GRID
        integer = sum(i*round(a*hand.GRID) for i, a in enumerate(probs, 1))
        assert abs(arb(integer)/hand.GRID - expectation) < arb("2e-8")
        if name == "vacuum":
            assert duration.overlaps(expectation*step)
        else:
            assert estimates[name].overlaps(original["serial/" + name])
            assert estimates[name].overlaps(q2*cost**2) and estimates[name] > q2


def test_an_extra_wait_that_both_terminal_banks_miss():
    law = e.stops(.5, 3/16)["tick"]
    delayed = hand.delayed(law)
    assert abs(delayed.sum()-law.sum()) < 2e-15
    clean = e.predictions()["clean"]
    for offset in e.OFFSETS:
        for a, b in ((law, delayed), (e.fftconvolve(law, law), e.fftconvolve(delayed, delayed))):
            assert abs((a-b) @ clean[offset:offset+len(a)]) < 1e-14
    extra = (delayed-law) @ np.arange(len(law))/108
    assert .0012 < extra < .0013
    data = json.loads(hand.OUTPUT.read_bytes())
    ordinary, _ = hand.rates(data)
    delayed_probs = np.diff(np.rint(np.cumsum(delayed)*hand.GRID))/hand.GRID
    shifted = hand.sample(np.random.default_rng(42), delayed_probs)
    longer = hand.phase(data)*hand.mean(shifted, hand.N)
    assert longer > ordinary and (longer-ordinary).contains(float(extra))
