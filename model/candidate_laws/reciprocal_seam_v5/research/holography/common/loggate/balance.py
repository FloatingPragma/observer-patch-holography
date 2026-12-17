"""Measure eligibility before repair and check the finite entropy and survey responses."""

import json
from collections import Counter, defaultdict
from itertools import product
from math import log
from pathlib import Path

from ..consensus import history, response
from ..consensus.native import law
from ..contraction import survey

HERE = Path(__file__).resolve().parent


def eligible(a, b):
    z = abs(law.LOADS[a] - law.LOADS[b])
    return z == 2 or (z == 1 and law.Q[a] != law.Q[b])


def gate():
    totals = Counter()
    for a, b in product(range(7), repeat=2):
        active = eligible(a, b)
        terms = law.write(a, b)
        assert abs(sum(abs(t.amplitude) ** 2 for t in terms) - 1) < 1e-14
        assert all(
            t.flux == law.Q[t.left] - law.Q[a] == law.Q[b] - law.Q[t.right]
            for t in terms
        )
        p = sum(abs(t.amplitude) ** 2 for t in terms if t.flux != 0)
        assert abs(p - 0.5 * active) < 1e-14
        totals["eligible" if active else "unavailable"] += 1
    return dict(totals)


def address(reg, field, row):
    """Only opening charges, earlier signed transfers and the load receipts enter."""
    q = list(
        json.loads(
            (response.HERE.parent / "stationarity" / "ceiling.json").read_text()
        )["labels"]
    )
    q = [law.Q[x] for x in q]
    out = []
    for k, (_, u, v) in enumerate(reg["order"]):
        i, j = map(reg["sites"].index, (u, v))
        a, b = row[2 * k : 2 * k + 2]
        active = abs(a - b) == 2 or (abs(a - b) == 1 and q[i] != q[j])
        out.append((active, bool(field[k])))
        assert not field[k] or active
        q[i] += field[k]
        q[j] -= field[k]
    return out


def test_table(table):
    quiet, tied, moved = (
        table[k] for k in [(False, False), (True, False), (True, True)]
    )
    assert table[False, True] == 0 and tied == moved
    return [quiet, tied, moved]


def evaluate():
    reg, fields, archive = response.load()
    grouped, _, _ = history.histories()
    grouped_by_others = defaultdict(dict)
    primary = [Counter() for _ in reg["order"]]
    local = {}
    for idx, f in enumerate(fields):
        selected = Counter()
        for row, weight in grouped[f].items():
            status = address(reg, f, row)
            for i, evt in enumerate(status):
                primary[i][evt] += weight
            selected[status[11]] += weight
            if row[22] == 1:
                assert status[11][0] == (row[23] == 2)
        local[idx] = selected
        grouped_by_others[f[:11] + f[12:]][f[11]] = idx
    curves = json.loads((survey.HERE / "result.json").read_text())
    pairs = {}
    counters = Counter()
    # Decode m_j from the two monitors. Only then inspect the other completions.
    for v in grouped_by_others.values():
        if len(v) != 2:
            continue
        x, y = v[0], v[-3]
        na, nb, nc = test_table(local[x] + local[y])
        assert na > 0 and nb == nc > 0
        for i in (x, y):
            assert all(row[22] == 1 for row in grouped[fields[i]])
        m0 = nb / (na + nb)
        m1 = nc / nc
        exponent = log(m1 / m0)
        d = len(grouped[fields[x]])
        assert len(grouped[fields[y]]) == d - 1
        assert (d - 1) * (na + nb) == d * nb
        assert abs(exponent - log(d / (d - 1))) < 1e-14
        counters[str(d)] += 1
        pairs[x, y] = (na, nb, nc, exponent, d)
    # Controls: a common exponent inferred from just the matched pair, and a biased coin.
    base = log(4 / 3)
    assert len(pairs) == 98 and any(archive in pair for pair in pairs)
    data = {}
    for name, setting in curves["settings"].items():
        responses = []
        for x, y, d, vis0, vis1, beta in setting["cases"]:
            a, b, c, s, n = pairs[x, y]
            assert n == d and beta > 0
            responses.append([x, y, d, a, b, c, s, beta / s])
        data[name] = responses
    return {
        "manifest": reg["sha256"],
        "gate": gate(),
        "context_counts": dict(counters),
        "archive_index": archive,
        "per_link": [test_table(col) for col in primary],
        "transferred_coefficient_failures": sum(
            abs(row[3] - base) > 1e-10 for row in pairs.values()
        ),
        "biased_coin_residual": log(3),
        "slope_table": data,
    }


if __name__ == "__main__":
    report = evaluate()
    (HERE / "response.json").write_text(json.dumps(report, indent=2) + "\n")
    print({k: v for k, v in report.items() if k != "slope_table"})
