"""Level 1, no-wait peak work, arbitrary waits, and an isolated store."""

import argparse
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
import networkx as nx
from ..free_threshold import search
from ..work_record.energy_reference.check import energy_lines
from . import gates, barrier as b

HERE = Path(__file__).parent
S = 10**9


def three(g, groups):
    assert all(nx.is_connected(g.subgraph(v)) for v in groups)
    return nx.number_connected_components(g.subgraph(sum(groups, [])))


def run(archive=False):
    d, g = search.work.source(archive)
    m = search.work.Meter(g)
    _, lines = energy_lines(g, m)
    assert {tuple(sorted(e)) for e in g.subgraph(b.NODES).edges} == set(b.LINKS)
    assert len(b.SCHEMES) == 22
    assert {frozenset(e) for e in [(0, 16), (16, 12)]} <= {
        frozenset(e) for e in nx.bridges(g)
    }
    assert g.has_edge(3, 0) and set(g[12]) == {16} and set(g[16]) == {0, 12}
    den = 18 * m.den
    out = dict(
        release=d["release"],
        manifest_sha256=search.work.MANIFEST,
        source_sha256=search.work.HASH,
        lines_sha256=lines,
        quiet_swap_columns=search.work.kernel(),
        links=b.LINKS,
        unit=S,
    )
    prices = []
    for p, name in enumerate(("neutral", "positive")):
        r = d[name]
        assert F(r["residual_radius"]) < F(175, 100000)
        alt = [3, 0, 16, 1, 18, 28, 25, 27, 66, r["sites"][-1]]
        assert three(g, [alt[:3], alt[3:6], alt[6:9]]) == 1
        assert three(g, [[0, 16, 12], alt[3:6], alt[6:9]]) == 2
        assert three(g, [r["sites"][:3], [33, 35, 74], r["sites"][6:9]]) == 2
        cnt = Counter()
        peak = []
        for i, row in enumerate(r["rows"]):
            x = gates.stock(r["sites"], row["q"])
            cfg = gates.pack(x)
            assert m.work(cfg) == F(row["gradient"]) < F(103, 100)
            q = gates.pattern(g, cfg)
            cnt["matchings"] += gates.count(m, q)
            assert gates.bank(m, x) == 0
            y = gates.stock(alt, row["q"])
            paid = gates.bank(m, y)
            cnt[f"paid_{paid}"] += 1
            if y.get(0) == 4 and (y.get(16), y.get(12)) == (1, 1):
                assert paid == 4 and not y.get(3)
                cnt["bank_split"] += 1
            if q[36] == q[78] == 0:
                for path in [[36, 74, 33, 13], [78, 79, 77, 38]]:
                    for a, c in zip(path, path[1:]):
                        assert g.has_edge(a, c) and x[a] == 4 and not x.get(c)
                        assert gates.cross(x, a, c, 0) == 0
                assert set(gates.pack(x)[0]) == set(cfg[0])
                assert three(g, [r["sites"][:3], [10, 11, 13], [37, 39, 38]]) == 3
                cnt["neutral_moves"] += 1
            if q[10] != -3:
                continue
            assert tuple(q[j] for j in b.NODES) == b.SOURCE
            raw, grad = b.prices(m, q)
            prices.append(raw)
            lo = b.minimum(grad, relax=True)[0]
            h, path = b.minimum(raw)
            assert 0 < lo < h
            peak.append([i, lo * S // den, h * S // den])
        out[name] = dict(counts=dict(cnt), peak_index_relaxed_nominal=peak)

    def worst(y, f):
        return max(r(y, f) for r in prices)

    h, _ = b.minimum(worst)
    k, path = b.minimum(worst, serial=True)
    assert k == h and k * 10 < 4 * den
    assert max(worst(None, f) for f in b.direct(path)) == h
    out["common"] = dict(peak=h * S // den, schedule=[x for (x,) in path])
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    p.add_argument("--archive", action="store_true")
    opt = p.parse_args()
    raw = json.dumps(run(opt.archive), indent=2) + "\n"
    dest = HERE / "receipt.json"
    if opt.write:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print("Verified local and full graph comparisons.")
