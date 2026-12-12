"""Independent replay of the two counters and full-cutoff partition sums."""

from collections import Counter
from fractions import Fraction as Q
import json
from math import exp, fsum, log
from unittest.mock import patch

import pytest

from . import measure as m


DATA = json.loads((m.HERE / "record.json").read_bytes())


def test_replay():
    assert m.record() == DATA


def test_booked_signs():
    # Independent count directly at both sides of each registered comparison.
    rows = m.routes.deposited()
    events = []
    signs = Counter()
    for i, (load, ports, e, _) in rows.items():
        if load != 1 or e[7] == -128:
            continue
        j = ports[e[7]]
        if j not in rows or rows[j][0] != 1 or j < i:
            continue
        other = rows[j][2]
        x = e[3] - e[4]
        assert x == other[4] - other[3] == other[5] - e[5]
        assert e[4] == other[4] == 0
        if x % 3:
            events.append([i, j, x])
        signs[x] += 1
    assert signs == {-4: 3, -1: 7, 0: 26, 1: 4, 3: 3, 4: 6}
    assert events == DATA["charges"]["changed"]
    # Swapping two different weak levels changes electric charge only.
    assert m.centre_changes([(0, 1, 3)], {0: -3, 1: 0}) == (1, [])
    with pytest.raises(AssertionError):
        m.centre_changes([(0, 1, 1)], {0: -3, 1: 0})


def direct(group, t):
    # No cutoff pruning. Spin j and Dynkin indices use the paper formulas.
    if group == 2:
        states = [
            (2 * j + 1, j * (j + 1), j != int(j), j >= 1, j >= 1.5)
            for j in [i / 2 for i in range(121)]
        ]
    else:
        states = [
            (
                (p + 1) * (q + 1) * (p + q + 2) / 2,
                ((p + 1) ** 2 + (q + 1) ** 2 + (p + 1) * (q + 1) - 3) / 3,
                (p + 2 * q) % 3 != 0,
                p + q >= 2,
                p > 1 or q > 1,
            )
            for p in range(91)
            for q in range(91)
        ]
    weighted = [
        (d * exp(-t * c), center, log(d), high, beyond)
        for d, c, center, high, beyond in states
    ]
    z = fsum(row[0] for row in weighted)
    return [fsum(row[0] * row[k] for row in weighted) / z for k in range(1, 5)]


def test_all_finite_sectors():
    for panel in DATA["detectors"].values():
        for group in (2, 3):
            record = panel["exact"]["groups"][str(group)]
            lo, hi = (x / 1e6 for x in record["t"])
            assert direct(group, lo)[0] > Q(record["counter"]) > direct(group, hi)[0]
            _, ell, high, beyond = direct(group, (lo + hi) / 2)
            for name, x in zip(
                ("ell", "higher", "beyond_pair"), (ell, high, beyond), strict=True
            ):
                a, b = record[name]
                assert a < x * 1e6 < b
            assert beyond > 0
        assert panel["sensitivity"]["four_ell"][0] > DATA["comparison"]["pixel"][1]


def test_target_free_positive_control():
    # Different heat times, no pixel or running couplings in this construction.
    m.iv.dps = 40
    a, b = direct(2, 1.55), direct(3, 3.25)
    with patch.object(m, "prediction", side_effect=AssertionError):
        r = m.calibrate(Q(a[0]), Q(b[0]))
    low, high = r["four_ell"]
    assert low < 4e6 * (a[1] + b[1]) < high
    with pytest.raises(ValueError):
        m.inverse(2, Q(0))


def test_unknown_stationary_spectators():
    # The same additive character offset at either stage can be arbitrary.
    raw, _ = m.acquire()
    addresses = raw["original_singles"]
    (word,) = m.routes.decode(
        raw["scans"]["original"][str(raw["readers"][0])]["outward_changes"]
    )
    charge = dict(zip(addresses, word, strict=True))
    for modulus in (2, 3):

        def character(x):
            return int(x != 1) if modulus == 2 else x % 3

        totals = []
        for i, j, _ in raw["booked_inside"]:
            if i in charge and j in charge:
                totals.append(
                    min(
                        sum(
                            (character(charge[site]) + s) % modulus != 0
                            for site in (i, j)
                        )
                        for s in range(modulus)
                    )
                )
        lower = Q(sum(totals), 2 * len(totals))
        assert lower == Q(DATA["pooled_minimum_per_centre"]) == Q(10, 49)
        assert lower > Q(DATA["comparison"]["groups"]["3"]["counter"][1], 10**6)
