"""Finite basis, detector and disclosure checks on complete settlements."""

from copy import deepcopy
import numpy as np
import pytest

from ..unison_loom.connection import Y
from ..unison_spindle.law import STEP
from .apparatus import Relay, Setting
from .audit import check_booking
from .forecast import natural, prob
from .isolated import compare
from .paths import check
from .law import settle
from .records import cut0, forecast, receive
from .release import pack, restore
from .remote import measured
from .slot import Induction, phase, shift
from .study import measure


def test_source_and_free_gate():
    theta = 0.47
    # Positive, negative and neutral character on the same element.
    link = np.diag(np.exp(theta * np.diag(Y)))
    for q in (-1, 0, 1):
        assert phase(link, q) == pytest.approx(np.exp(1j * q * theta))
        assert phase(STEP, q) == pytest.approx(np.exp(-1j * natural(q)))


def test_one_link_and_gaussian_conditioning():
    field = Induction(
        np.array([2, 2]), np.array([1, 0]), np.random.default_rng(42), "minus", np.array([[0, 1]])
    )
    layer = [np.zeros((5, 1), int)]
    layer[0][2] = 1
    pulse = np.eye(5)[None]
    words = np.full((2, 3), 80)
    field.contact(layer, np.array([0]), words, pulse, pulse)
    a = (0, ())
    b = (1, ((0, 1),))
    assert field.psi[b] / field.psi[a] == pytest.approx(1j)
    z = field.meter(np.zeros(1), np.array([0.25]), 1 / 3)[0]
    # Two equal priors. Compare against both absolute likelihoods.
    expected = np.exp(-((z - 1) ** 2) / 6) / (np.exp(-((z - 1) ** 2) / 6) + np.exp(-z * z / 6))
    assert abs(field.psi[b]) ** 2 == pytest.approx(expected)
    assert abs(field.psi[a]) ** 2 == pytest.approx(1 - expected)
    assert (field.psi[b] / field.psi[a]).real == pytest.approx(0.0)
    field.psi = {(1, ()): 1.0}
    with pytest.raises(ValueError, match="regional balance"):
        field.verify()


def test_link_boundary_is_a_singleton():
    assert shift(((2, 1),), 2, 1) is None
    assert shift(((2, -1),), 2, -1) is None
    assert shift(((1, -1), (2, 1)), 2, -1) == ((1, -1),)
    # A closed circulation is compatible with a charge at its source.
    field = Induction(
        np.array([2, 2, 1]),
        np.array([1, 0, 0]),
        np.random.default_rng(3),
        "minus",
        np.array([[0, 1], [1, 2], [0, 2]]),
    )
    key = ((0, 1), (1, 1), (2, -1))
    field.psi = {(0, key): 1.0}
    field.verify()
    matrix = np.eye(5)[None]
    field.contact(
        [np.array([[0], [0], [1], [0], [0]])], np.array([0]), np.full((2, 3), 80), matrix, matrix
    )
    assert field.psi == {(0, key): pytest.approx(field.step)}


@pytest.mark.parametrize(
    "cfg,d,info,cross",
    [
        (Setting("left", True), -1, 3, True),
        (Setting("left"), -2, 3, True),
        (Setting("deep"), -4, 6, True),
        (Setting("loop"), -4, 11, False),
    ],
)
def test_receivers_and_return(cfg, d, info, cross):
    sample = settle(0, 2000544, fixture=cfg)
    assert pack(restore(pack(sample))) == pack(sample)
    x = measure(sample, "minus", cfg)["pred"][0]
    assert x["d"] == d and x["info"] == info and x["same"] == cross
    assert x["source"] == pytest.approx(cut0(sample))
    if not cross:
        assert prob(x, -1) == 0.5
    reading = receive(sample, "minus")
    # Remove all forbidden inputs, including the final slot, words,
    # visits, field close and any subsequent reports.
    reading["codes"][cfg.delay :] = -1
    reading["lab"][cfg.delay :] = -1
    reading["series"]["close"][cfg.delay :] = np.nan
    reading["series"]["rate"][:] = np.nan
    del reading["hands"], reading["gains"], reading["loads"]
    assert forecast(reading, cfg.delay, -1) == x


@pytest.mark.parametrize("arm", ("minus", "plus", "neutral", "erased"))
def test_local_phase_and_remote_meter(arm):
    left, right = [settle(0, 2000545, arm, fixture=Relay("left", True, flag)) for flag in (False, True)]
    for k in ("rate", "lo", "hi", "close"):
        np.testing.assert_array_equal(left[1][k][0], right[1][k][0])
    records = [receive(s, arm, (0, 6, 15)) for s in (left, right)]
    assert np.array_equal(records[0]["codes"], records[1]["codes"])
    q = {"minus": -1, "plus": 1, "neutral": 0, "erased": -1}[arm]
    a, b = [prob(forecast(d, 2, q), q, erase=arm == "erased") for d in records]
    if q == 0:
        assert a == pytest.approx(b)
    else:
        assert a + b == pytest.approx(1.0)
    if arm == "minus":
        assert a == pytest.approx(0.790450032842, abs=1.0e-9)
    z = measured(left)
    changed = deepcopy(left)
    changed[2]["hand"][:] = 0
    assert z == measured(changed)
    with pytest.raises(ValueError):
        receive(changed, arm, (0, 6, 15))
    changed = deepcopy(left)
    changed[2]["local_root"][15, 0] ^= 1
    with pytest.raises(ValueError, match="seal"):
        receive(changed, arm, (0, 6, 15))


def test_uncontrolled_and_inactive_bookings():
    for seed in range(41, 49):
        sample = settle(0, seed)
        d = receive(sample, "minus")
        assert (d["hands"] > 0).sum() <= 1
    with pytest.raises(ValueError, match="Level 0"):
        settle(1, 37, fixture=Setting("deep"))


def test_declared_arm_and_independent_booking_replay():
    cfg = Relay("left", True, True)
    sample = settle(0, 2000545, fixture=cfg)
    job = (0, 2000545, "minus", cfg)
    check_booking(sample, job)
    # The unshifted pulse has the same booking number and launch.
    with pytest.raises(ValueError, match="booking readings"):
        check_booking(sample, (0, 2000545, "minus", Relay("left", True, False)))
    changed = deepcopy(sample)
    changed[0]["law"] = "unison_induction_frozen"
    with pytest.raises(ValueError, match="unknown arm"):
        receive(changed, "frozen")
    # A supported declaration can also be wrong for these records.
    changed[0]["law"] = "unison_induction_plus"
    with pytest.raises(ValueError, match="booking readings"):
        check_booking(changed, (0, 2000545, "plus", cfg))
    changed = deepcopy(sample)
    changed[2]["local_root"][14, 0] ^= 1
    with pytest.raises(ValueError, match="bad commit"):
        check_booking(changed, job)


def test_isolated_route():
    rows = [compare(seed) for seed in range(29400000, 29400003)]
    assert any(r["electric_change"] for r in rows)


@pytest.mark.parametrize(
    "arm,cfg,q",
    [
        ("minus", Setting("deep"), -1),
        ("plus", Setting("loop"), 1),
        ("neutral", Setting("left", True), 0),
        ("erased", Setting("left"), -1),
        ("idle", Setting("left"), -1),
        ("minus", Relay("left", True, True), -1),
    ],
)
def test_independent_paths(arm, cfg, q):
    cases = [settle(0, seed, arm, fixture=cfg) for seed in (2000543, 2000544)]
    xs = [forecast(receive(sample, arm), cfg.delay, q) for sample in cases]
    answer = [prob(x, q, erase=arm == "erased", omega=0 if arm == "idle" else None) for x in xs]
    assert check(arm, cases, cfg.delay, answer) < 1.0e-9
