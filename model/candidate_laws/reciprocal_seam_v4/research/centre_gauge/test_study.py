"""Independent shell, detector and held-boundary checks."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from .study import (
    Contact,
    LABELS,
    Q,
    Y,
    delivery,
    flight,
    full,
    masks,
    price,
    reference,
    relay,
    residual,
    run,
    share,
)


def test_first_and_second_core():
    for i in LABELS:
        q = Q[i]
        no_credit = Contact(i, 0, 0, 9, 0, 0)
        assert full(no_credit) == no_credit
        short = Contact(i, 0, 0, 8, 0, 1)
        assert (full(short) == short) == (i == 5)
        assert flight(i, None) == [Contact(0, i, -q, 9 - q * q, (-Y[i]) % 6, 0)]
        for z in range(6):
            route = flight(i, z)
            end = (z - Y[i]) % 6
            credit = price(z) - price(end)
            assert len(route) == 1 + int(credit >= 0)
            if credit >= 0:
                assert route[-1] == Contact(0, i, -q, 9 - q * q, end, credit)
    assert [sum(price(z) for _, z in reference(i)) for i in LABELS] == [3, 3, 3, 6, 6]


def test_every_residual_and_smallest_block_control():
    for z in (None, 1, 5):
        for i, k in product(LABELS, repeat=2):
            if Y[i] != Y[k]:
                continue
            route = flight(i, z)
            links, credit, draw = residual(i, k, route)
            f = Q[k] - Q[i]
            assert draw == -f and credit == 1
            assert links == tuple(
                (f, 9 - f * f, a) for a in ([0] if z is None else [0, z])
            )
        # Check all code coherences, including both weak-flip directions.
        clean = sum(masks(z))
        for i, k in product(LABELS, repeat=2):
            assert clean[k - 1, i - 1] == (Y[i] == Y[k])
        for copied in (False, True):
            mark = sum(np.outer(g.diagonal(), g.diagonal()) for g in masks(z, copied))
            assert mark.sum() == (13 if copied else 25)
    for i, k in product(LABELS, repeat=2):
        for a, b in product(range(4), repeat=2):
            pair = share(i, k, a, b)
            assert pair == ((b, a) if Y[i] == Y[k] and abs(a - b) == 1 else (a, b))
            assert share(i, k, *pair) == (a, b)
    assert relay() == [[p, p, p, 1, 1] for p in (1, 0.5, 0, 0.5, 1)]


def test_entire_booked_table():
    record = json.loads(Path(__file__).with_name("result.json").read_text())
    data = run()
    assert data["calibration_sha256"] == delivery.TABLE_HASH
    assert data["two_links"] == record["two_links"]
    for name, result in data["results"].items():
        assert result["probabilities"] == 904320
        expected = record["results"][name]
        for k, v in result.items():
            np.testing.assert_allclose(v, expected[k], atol=5e-12, rtol=0)
    yes = data["results"]["retained"]
    assert yes["largest_error"] < 5e-12
    assert yes["rank"] == [9, 10, 12] and yes["joint_min"] > 0.004
    no = data["results"]["copied_z"]
    assert no["chart_shift"] > 0.168 and no["rank"] == [5, 9, 10]
