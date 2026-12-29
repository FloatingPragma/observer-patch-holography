"""Audit remote credits using only ordinal payment links and local pages."""

from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
joint = run_path(str(HERE / "joint.py"))
W, B, J, C, X, U, R = (joint[k] for k in ("W", "B", "J", "C", "X", "U", "R"))
PAIRS = ((W, B), (W, X), (W, C), (J, B))


def load():
    return json.loads(gzip.decompress((HERE / "reports.json.gz").read_bytes()))


def trace(pages, caught):
    """X alone among the readers has an earlier receipt, never yet forwarded."""
    offsets = {X: int(caught)}
    keys = (W, B, J, C, X)
    incoming, outgoing = defaultdict(list), defaultdict(list)
    ordinal = Counter()
    for u, page in pages.items():
        for edge in page:
            if edge[0] == u:
                outgoing[edge].append(len(incoming[u]))
            else:
                incoming[u].append((edge, ordinal[edge]))
                ordinal[edge] += 1

    @lru_cache(None)
    def dates(u, k):
        if not k:
            return tuple(offsets.get(v, 0) if u == v else 0 for v in keys)
        edge, i = incoming[u][k-1]
        payer = dates(edge[0], outgoing[edge][i])
        old = dates(u, k-1)
        return tuple(k + offsets.get(u, 0) if u == v else max(a, b)
                     for v, a, b in zip(keys, old, payer, strict=True))

    def peer(u, v):
        return [0]*offsets.get(u, 0) + [
            dates(u, k)[keys.index(v)] for k in range(1, len(incoming[u])+1)
        ]

    rows = [[peer(u, v), peer(v, u)] for u, v in PAIRS]
    dates.cache_clear()
    return rows


def check(panels, reports):
    """Compare native marks, both local histories and the registered forecasts."""
    assert len(panels) == len(reports) == 2
    expected = {f"{q}/{q-1}/10/{arm}" for q, arm in
                product((1, 2), ("both", "miss", "no-marker"))}
    first = None
    for panel, results in zip(panels, reports, strict=True):
        assert set(results) == expected
        assert all(len(rows) == 4 for rows in results.values())
        for i in range(4):
            classified = defaultdict(set)
            for key, rows in results.items():
                q, _, _, control = key.split("/")
                both, caught = control == "both", control != "miss"
                raw = panel["trials"][key][i]
                sink = (33358354, 33358365) if control != "no-marker" else None
                pages = R["decode"](raw, panel["slots"], i % 2, i // 2, sink)
                assert rows[i] == trace(pages, caught)
                for (u, v), (left, right) in zip(PAIRS, rows[i], strict=True):
                    a = (raw.get(str(u)), tuple(left))
                    b = (raw.get(str(v)), tuple(right))
                    classified[u, v].add(a)
                    classified[v, u].add(b)
                    classified[u, v, "pooled"].add((a, b))
                wb, wx, wc, jb = rows[i]
                assert wb[0][0] == 2 + int(both)
                assert wx[0][0] == 2 * int(caught)
                assert wc[0][0] == int(caught and q == "2")
                b = joint["inbound"](pages[B], B)
                assert b[1] in (U, J) and jb[1][0] == 0
                if caught:
                    k = b.index(J)
                    assert k in (1, 2) and jb[1][:k] == [0]*k
                    assert jb[1][k] == int(q) + 1
                else:
                    assert J not in b and not any(jb[1])
                trials = panel["trials"]
                if both:
                    for site in (W, B):
                        assert raw[str(site)] == trials["1/0/10/both"][i][str(site)]
                else:
                    assert raw[str(W)] == trials["1/0/10/miss"][i][str(W)]
            summary = [(len(classified[u, v]), len(classified[v, u]),
                        len(classified[u, v, "pooled"])) for u, v in PAIRS]
            assert [a for a, b, c in summary] == [2, 3, 4, 4]
            assert [c for a, b, c in summary] == [3, 3, 6, 6]
            if first is None:
                first = summary
            assert summary == first
    return first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(joint["load"](), load()))
