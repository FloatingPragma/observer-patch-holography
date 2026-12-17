"""Archive controls and a three-home example of endogenous sample size."""

import json
from collections import Counter, defaultdict
from itertools import product
from math import isclose, log

import pytest
from model.candidate_laws.reciprocal_seam_v5 import dynamics
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.loggate.archives import (
    balance,
    scan,
)


def test_replay():
    result = balance.study()
    assert result == json.loads((scan.HERE / "balance.json").read_text())
    for level in result["levels"]:
        m = level["enabled"]
        derivative = level["derivatives"]
        assert (
            abs(derivative["H_slope"] - derivative["a_zero"] - m["log_odds"]) < 2.0e-11
        )
        assert m["compatible"]
        assert all(trial["compatible"] for trial in level["predictable_tests"].values())
        assert m["zeros"] + m["ones"] < derivative["active"]
        assert level["controls"]["equal_charge_motion"]["compatible"]
    assert not result["levels"][-1]["controls"]["control_all_unequal_loads"][
        "compatible"
    ]


def test_law_all_sharp_inputs_and_orientation():
    lookup, signature = scan.tables()
    for a, b in product(range(7), repeat=2):
        p = 0
        for term in dynamics.write(a, b, 0):
            x, y = term.left, term.right
            e = term.flux
            if e:
                p += abs(term.amplitude) ** 2
            code = lookup[(a + 16 * b) + 256 * (x + 16 * y) + 65536 * (e % 256)]
            assert code and signature[code][1:] == (a, b, x, y, e)
        assert isclose(p, 0.5 if balance.enabled(a, b) else 0)
        assert balance.enabled(a, b) == balance.enabled(b, a)
    # The same incoming loads and first-end charge can produce opposite eligibility.
    assert balance.enabled(0, 1) and not balance.enabled(0, 4)
    assert scan.LOAD[1] == scan.LOAD[4]


def test_conditional_on_final_eligibility_is_not_binomial():
    # R=1 at the first contact. A transfer disarms the second.
    outcomes = defaultdict(float)
    for (_, links, tape), amp in dynamics.primary(
        (0, 1, 0), [(0, 1), (1, 2)], [0, 0]
    ).items():
        n = sum(a != b for _, _, a, b, _ in tape)
        outcomes[n, sum(bool(e) for e in links)] += abs(amp) ** 2
    assert outcomes == pytest.approx({(1, 1): 0.5, (2, 0): 0.25, (2, 1): 0.25})
    assert abs(sum((2 * s - n) * p for (n, s), p in outcomes.items())) < 1e-14


def test_corrupted_field_or_placement():
    lookup, _ = scan.tables()
    row = bytearray(24)
    row[12] = 1
    row[17:20] = bytes((16, 1, 1))
    assert scan.consume(row, lookup).sum() == 1
    for change in ((16, 1, 255), (16, 0, 0), (16, 16, 1)):
        row[17:20] = bytes(change)
        with pytest.raises(ValueError):
            scan.consume(row, lookup)


def test_reference_must_be_fixed():
    def h(p):
        return -p * log(p) - (1 - p) * log(1 - p)

    for q in (0.1, 0.2, 0.3):
        a = log((1 - q) / q)
        assert abs(h(q) + (1 - q) * a + log(q)) < 1e-14
        assert h(q + 0.01) + (1 - q - 0.01) * a < -log(q)
        assert h(q - 0.01) + (1 - q + 0.01) * a < -log(q)


def test_all_signed_transfers_agree():
    raw = json.loads((scan.HERE / "scan.json").read_text())
    for data in raw["levels"]:
        counts = Counter()
        for _, a, b, x, y, field, low, high in data["receipts"]:
            assert (
                field == dynamics.Q[x] - dynamics.Q[a] == dynamics.Q[b] - dynamics.Q[y]
            )
            assert field == 0 or balance.enabled(a, b)
            counts[field] += low + high
        assert sum(counts.values()) == data["active"]
        assert sum(k * k * v for k, v in counts.items()) == data["sum_squared_flux"]
