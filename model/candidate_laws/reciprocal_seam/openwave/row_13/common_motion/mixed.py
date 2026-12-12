"""Count all disconnected reports, charging every inventory failure against success."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from . import test_floor as audit
from ..neutral_floor.check_positive import verify
from ..coherent_exit.support import source, Meter

HERE = Path(__file__).parent
U = 10**12
PPM = 10**6


def neutral(R, d, cap):
    # Sum an internal cost and six outside distances per owner.
    limit = int(cap * 324 * d)
    neighbors = [sorted(range(80), key=row.__getitem__)[:9] for row in R]
    raw = []
    for t in combinations(range(80), 3):
        cost = 18 * sum(R[i][j] for i, j in combinations(t, 2))
        other = sum(sum([R[i][j] for j in neighbors[i] if j not in t][:6]) for i in t)
        raw.append((cost + other, t, cost))
    least = min(raw)[0]
    shortlist = [(a, t) for a, t, _ in raw if a + 2 * least <= limit]
    inside = {t: c for a, t, c in raw if a + 2 * least <= limit}
    cross = {
        (t, u): 2 * sum(R[i][j] for i in t for j in u)
        for (_, t), (_, u) in combinations(sorted(shortlist), 2)
    }
    for t, u, v in audit.candidates(shortlist, limit):
        price = (
            inside[t] + inside[u] + inside[v] + cross[t, u] + cross[t, v] + cross[u, v]
        )
        core = t + u + v
        if price <= limit:
            yield F(price, 324 * d), core + (min(set(range(80)) - set(core)),)


def analyse(name, g, R, d, G, m):
    positive = name == "positive"
    rank = 9 if positive else 8
    cap = F(634 if positive else 611, 1000)
    q = audit.charges(positive)
    if positive:
        layouts = [(mu, s) for mu, s, _ in verify(g, R, d, cap)[1]]
    else:
        layouts = list(neutral(R, d, cap))
    tables = [[], []]
    for mu, s in layouts:
        # Independent exact quadratic, also check moment scaling.
        w = ((q @ G[np.ix_(s, s)]) * q).sum(axis=1)
        den = 18 * d
        assert mu == F(int(sum(w)), 81 * den)
        var = F(int(w @ w), 81 * den**2) - mu**2
        assert max(w) <= den * rank * mu and 0 <= var <= (rank - 1) * mu**2
        tables[int(not nx.is_connected(g.subgraph(s[:9])))].append((mu, var, s))
    # Cross-check the near part with the separate enumeration and
    # recompute both extremizers at a different reference potential.
    near = F(607, 1000) if positive else F(596655633, 10**9)
    find = audit.positive_layouts if positive else audit.neutral_layouts
    assert {audit.canonical(s) for mu, s in layouts if mu <= near} == {
        audit.canonical(s) for s in find(R, d)
    }
    first = []
    for table in tables:
        mu, var, s = min(table)
        z = [F(int(v @ m.exact[np.ix_(s, s)] @ v), 18 * m.den) for v in q]
        assert sum(z) / 81 == mu and sum((t - mu) ** 2 for t in z) / 81 == var
        first.append((mu, var))
    # Certify the minimizing layout over the full penalty interval.
    low = 100 if positive else 190
    for lam in [low, 600]:
        for (mu, var), table in zip(first, tables, strict=True):
            assert min(a - b / lam for a, b, _ in table) == mu - var / lam
    assert cap - (rank - 1) * cap**2 / low > first[1][0]
    assert low > 4 * (rank - 1) and 2 * (1 - F(12, low)) > 1
    receipt = audit.RESULT[name]
    cases = {}
    for key, bill, error in [
        ("budget", receipt["allowed_upper"], 10**6),
        ("zero_deposit", receipt["release_upper"], 10**6),
        (
            "connected_cost",
            receipt["together"]["released_upper"],
            receipt["together"]["exchange_deficit_upper"],
        ),
    ]:

        def fraction(lam):
            c, s = (a - b / lam for a, b in first)
            assert 0 < c < s
            return (F(bill, U) - c + (s + lam) * F(error, 3 * U)) / (s - c)

        bound, lam = min((fraction(i), i) for i in range(low, 601))
        assert 0 < bound < 1
        cases[key] = dict(
            work_upper=bill,
            deficit_upper=error,
            penalty=lam,
            upper_ppm=-(-bound * PPM // 1),
        )
    # Classical mixture of unchanged and completely separated outputs.
    achieved = int(PPM * F(U, 150 * receipt["apart"]["mean_change_upper"]))
    assert receipt["apart"]["exchange_deficit_upper"] < 10**6
    assert achieved < cases["budget"]["upper_ppm"]
    return dict(
        cap=str(cap),
        counts=list(map(len, tables)),
        cases=cases,
        achievable_ppm=achieved,
        minimizing_moments=[[str(a), str(b)] for a, b in first],
    )


def run():
    g, R, d, G = audit.resistance()
    launch = HERE.parent / "contrast_floor/readings.json"
    assert sha256(launch.read_bytes()).hexdigest() == audit.RESULT["contrast_sha256"]
    record = json.loads(launch.read_bytes())
    for name in ("neutral", "positive"):
        assert F(record[name]["deficit_upper"]["value"]) < F(1, PPM)
        assert audit.RESULT[name]["apart"]["pieces"] > 1
    _, original = source()
    assert set(map(frozenset, g.edges)) == set(map(frozenset, original.edges))
    m = Meter(original)
    report = {name: analyse(name, g, R, d, G, m) for name in ("neutral", "positive")}
    return dict(
        release=audit.RESULT["release"],
        manifest_sha256=audit.RESULT["manifest_sha256"],
        source_sha256=sha256((HERE / "result.json").read_bytes()).hexdigest(),
        unit=U,
        **report,
    )


if __name__ == "__main__":
    result = run()
    path = HERE / "mixed.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(path.read_text()) == result
    for name in ("neutral", "positive"):
        print(name, result[name]["cases"], result[name]["achievable_ppm"])
