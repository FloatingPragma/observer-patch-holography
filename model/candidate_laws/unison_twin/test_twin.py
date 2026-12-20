"""An independent check of the order, clock and signalling assumptions."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison import candidate
from ..unison_spindle.law import STEP
from ..unison_induction.law import execute
from .decode import RATE, decode, evaluate
from .law import Bench, Ports, Twin, settle, receive
from .routes import Trip
from .release import CASES, read, forecast


def test_ports_on_refinements():
    for level in range(4):
        faces = sphere.sphere(level).tolist()
        n = len(faces)
        log = dict(
            level=level, faces=faces, neighbors=sphere.adjacency(faces), ballots=list(range(n))
        )
        base = candidate.appointments(log)
        visits, order, idx, *_ = Ports.order(log, base)
        assert sorted(order) == sorted(base[1])
        assert sorted(idx) == list(range(3 * n // 2))
        assert [len(row[0]) for row in sphere._layers(order, visits)] == [n // 2] * 3
        assert all(sorted(row) == sorted(log["neighbors"][i]) for i, row in enumerate(visits))


def test_exterior_minors_and_quiet_clock():
    # Build all four seven-mode Slater determinants in the three five-mode slots.
    axes = []
    for a, b in product([0, 1], repeat=2):
        axes.append([5 * a + i for i in range(3)] + [5 * b + i for i in (3, 4)] + [13, 14])

    def exterior(u):
        return np.array([[np.linalg.det(u[np.ix_(r, s)]) for s in axes] for r in axes])

    w = ports.pulse(7, 1.3) @ ports.pulse(3, -0.17)
    assert np.allclose(exterior(np.kron(np.eye(3), w)), np.eye(4) * np.linalg.det(w[3:, 3:]))
    u = np.eye(15, dtype=complex)
    u[5:10, 5:10] = STEP
    np.testing.assert_allclose(
        exterior(u),
        np.diag(np.exp(-2j * (np.array(list(product([0, 1], repeat=2))) @ RATE))),
        atol=2e-13,
    )
    b = Bench()
    for k in range(25):
        np.testing.assert_allclose(b.phase(), np.exp(-1j * RATE * k), atol=1.0e-12)
        b.tick()


@pytest.mark.parametrize("order,case", CASES)
def test_complete(order, case):
    arm = order + "_y"
    for seed in [107, 110]:
        sample = settle(seed, arm, Trip(case))
        signs = read(sample, arm, case)
        if case != "wild":
            assert set(signs) <= {-1, 1}
        elif order == "ports":
            d = receive(sample, arm)
            h, moves, holds = signs[:3]
            t = len(d["codes"]) - 1
            s = np.flatnonzero(d["codes"][t, h] // 9 == 6).item()
            assert moves + holds == 3 * t + s


def test_sign_and_identity_mutations():
    sample = settle(91, "ports_y", Trip("out2"))
    forged = deepcopy(sample)
    forged[1]["lab"][-1, 0, 12] *= -1
    with pytest.raises(ValueError, match="commitment"):
        receive(forged, "ports_y")
    forged = deepcopy(sample)
    forged[0]["law"] = Twin.law + "_ports_x"
    with pytest.raises(ValueError, match="basis"):
        receive(forged, "ports_x")
    forged = deepcopy(sample)
    forged[0]["law"] = Twin.law + "_ballot_y"
    with pytest.raises(ValueError, match="priority"):
        receive(forged, "ballot_y")


def test_decoding_and_aliases():
    n = 384
    z = np.exp(1j * np.r_[2 * RATE, 8 * RATE])
    x, y = [(2 * np.rint(n * (1 + v) / 2) - n).astype(int) for v in [z.real, z.imag]]

    def inside(t, values):
        return any(lo <= t <= hi for lo, hi in values)

    home, traveller = decode(x, y, n)
    assert inside(2, home) and inside(4, traveller)
    assert not inside(4, home) and not inside(2, traveller)
    # A long winding almost repeats both readings. Use denominator 144.
    a, b = decode(x, y, n, start=1728, end=1742)
    assert inside(1730, a) and inside(1732, b)
    with pytest.raises(ValueError, match="invalid sign sum"):
        decode(x, y + 1, n)


def test_common_energy_offset():
    # Path phase changes at every hold. Even individual signs must agree.
    class Shift(Twin):
        def __init__(self, *args):
            super().__init__(*args)
            self.step *= np.exp(0.94j)

    for name in ("wild", "pentagon", "back3"):
        a = settle(128, "ports_x", Trip(name))
        b = execute(Shift, 0, 128, "ports_x", None, Trip(name), protocol=Ports)
        assert a[0] == b[0]
        for old, new in zip(a[1:], b[1:], strict=True):
            assert old.keys() == new.keys()
            for field in old:
                np.testing.assert_array_equal(old[field], new[field])


def test_sign_receipt():
    r = json.loads(Path(__file__).with_name("readings.json").read_text())
    times = evaluate(r)
    for order, case in CASES:
        if case == "wild":
            continue
        key = order + "-" + case
        predicted = forecast(order, case)
        assert predicted == r["forecasts"][key]
        for intervals, t in zip(times[key], predicted, strict=True):
            [(lo, hi)] = intervals
            assert lo <= t <= hi and hi - lo < 0.4
        if len(predicted) == 3:
            [(a, b)], [(c, d)], [(e, f)] = times[key]
            assert 1.69 < a - f <= 2 <= b - e < 2.31
            assert -0.24 < c - f <= 0 <= d - e < 0.31
