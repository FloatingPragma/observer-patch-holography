"""Check enrollment and Gauss balance before and throughout each free trial."""

from collections import Counter
from itertools import pairwise
import json

import numpy as np
import pytest

from ...dynamics import CHARGE_THIRDS, swap_term
from . import visitor_balance as b


def test_disjoint_paid_frozen_paths():
    rows = json.loads(b.guide.guide.OUT.read_bytes())["rows"]
    receipt = json.loads(b.OUT.read_bytes())
    assert json.loads(json.dumps(b.report())) == receipt
    for name, (homes, edges) in b.guide.registration().items():
        panel = receipt["entries"][name]
        by_id = {r[1]: r for r in rows[name]}
        used = set(homes)
        for i in b.SITES:
            record = panel[str(i)]
            x = record["visitor"]
            path = record["path"]
            assert x == edges[i, 0][0] and x in path
            assert len(set(path)) == 4 and used.isdisjoint(path)
            used.update(path)
            for a, c in pairwise(path):
                r, s = by_id[a], by_id[c]
                j = r[6:9].index(s[0])
                k = r[9 + j]
                assert r[2] and s[2] and s[6 + k] == r[0] and s[9 + k] == j
                assert r[12 + j] == -s[12 + k] != -128 and s[12 + k] != -128
            for label in (1, 5):
                flux = record["flux"][str(label)]
                q = np.diff([0, *flux, 0])
                assert sorted(q) == [-3, 1, 1, 1]
                assert q[path.index(x)] == CHARGE_THIRDS[label]
                assert sum(e * e for e in flux) == record["price_numerator"] in (6, 14)
            assert record["flux"]["1"] == [-e for e in record["flux"]["5"][::-1]]
            k = path.index(x)
            labels = [1] * 4
            labels[3 - k] = 5
            field = record["flux"]["1"].copy()
            for j in range(2 - k, k - 1, -1):
                trial = swap_term(labels[j], labels[j + 1], field[j])
                labels[j], labels[j + 1], field[j] = trial.left, trial.right, trial.flux
            assert labels[k] == 5 and field == record["flux"]["5"]


@pytest.mark.parametrize("name", ["1235", "1544", "21352"])
def test_each_free_word_and_uncompensated_spoke(name):
    sheet = b.guide.registration()[name]
    panel = json.loads(b.OUT.read_bytes())["entries"][name]
    cases = [((i,), (a,)) for i in b.SITES for a in (1, 5)]
    cases.extend((p, (1, 1)) for p in ((2, 4), (3, 5)))
    for pair, labels in cases:
        s, *_ = b.guide.open_guide(sheet, pair, labels, field=0)
        assert not any(s.fluxes[0])
        paid = Counter()
        for j, a in zip(pair, labels, strict=True):
            row = panel[str(j)]
            for (x, y), e in zip(
                pairwise(row["path"]), row["flux"][str(a)], strict=True
            ):
                paid[x] += e
                paid[y] -= e
        exterior = [paid[x] for x in s.owners]
        assert tuple(exterior) == s.exterior
        out = np.tile(exterior, (len(s.words), 1))
        for (x, y), e in zip(s.edges, np.asarray(s.fluxes).T, strict=True):
            out[:, s.owners.index(x)] += e
            out[:, s.owners.index(y)] -= e
        np.testing.assert_array_equal(
            out, np.asarray(CHARGE_THIRDS)[np.asarray(s.words)]
        )
    # A neutral three-port parent has no free gateway for a fourth flux.
    for field in (-3, 3):
        s, *_ = b.guide.open_guide(sheet, (3,), (1,), field=field)
        hub = sheet[0][2]
        assert sum(hub in pair for pair in s.edges) == 3
        assert s.exterior[s.owners.index(hub)] == -field
