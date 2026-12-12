"""Verify the work, charge and signed-code constraints independently of ticket construction."""

from collections import Counter
from fractions import Fraction as F
import json
from math import isclose, log

from model.candidate_laws.reciprocal_seam.openwave.experiments.enclosing_survey import (
    matched,
)
from model.candidate_laws.reciprocal_seam.openwave.row_19.active_profile import (
    selector_57,
)


def test_costs_and_acceptance():
    data = json.loads((matched.HERE / "matched.json").read_bytes())
    bank, digest = selector_57.readings()
    assert digest == data["journal_sha256"]
    delta = {(b, c): z for b, c, z in data["increments"]}
    for k in range(3):
        rows = [r for r in bank if r[0] == k]
        changes = Counter()
        work = F(0)
        for _, b, c, _, energy in rows:
            assert energy == matched.price(k, b, c)
            z = delta.get((b, c), 0)
            assert abs(z) < data["baseline"]
            changes[matched.CHARGE[b], matched.CHARGE[c]] += z
            work += energy * z
        assert not any(changes.values()) and work == 0


def test_closed_form_survivors():
    data = matched.run()
    assert data["partitions"] == [5, 21147]
    assert data["combined"] == 2235978045
    assert len(data["fixed_survivors"]) == 4
    assert len(data["standardized_survivors"]) == 1
    dq = F(data["standardized_flag_shift"])
    assert dq == F(32, 1515)
    x = 1 / 15
    for code in data["fixed_survivors"]:
        flags = sum(len(k) - 1 for k in code)

        def h(t):
            v = x + t * float(dq)
            p = [x] + [7 / 15] * (2 - flags) + [v, 7 / 15 - v] * flags
            return -sum(a * log(a) for a in p)

        assert isclose(
            (h(1e-5) - h(-1e-5)) / 2e-5, flags * float(dq) * log(6), abs_tol=1e-9
        )
