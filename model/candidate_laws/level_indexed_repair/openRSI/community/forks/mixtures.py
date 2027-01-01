"""Check the turn tables and the first outbound payment at 33."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(
    str(
        HERE.parents[2]
        / "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/entries.py"
    )
)
TURNS = run_path(str(HERE / "read.py"))["turn_counts"]


def check():
    raw = gzip.decompress(E["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == E["DIGEST"]
    samples = {}
    for case, row in zip(E["cases"](), json.loads(raw), strict=True):
        seed, reverse, kind, sites = case
        if kind == "short":
            continue
        full = kind == "full"
        books, incoming = E["replay"](row, case)
        n = 141 if full else 18
        inside = E["REGION"] if full else E["CORE"]
        at, record, exits, cuts = Counter(), [], Counter(), set()
        last = dict.fromkeys(inside)
        for j in range(66 + n):
            if j >= 66:
                assert None not in last.values()
                cuts.add(tuple(last.values()))
            if j == 66:
                start = last.copy()
            prev, u = 2, 7
            path = []
            while u in last:
                r, k = books[u][at[u] : at[u] + 2]
                assert r == 11 + incoming[u].index(prev) and 8 <= k <= 10
                at[u] += 2
                last[u] = k - 8
                v = E["DOORS"][u][last[u]]
                path.append(u)
                if j >= 66:
                    if u == 0:
                        record.append((prev, v))
                    if path == [7, 0, 65, 0, 33]:
                        exits[k - 8] += 1
                prev, u = u, v
        assert start == last and len(cuts) == n
        data = TURNS(record, 7, (65, 33))
        if full:
            assert data == (24, 8, 9, 3)
            assert exits == {0: 3, 1: 3, 2: 2}
        else:
            assert data == (3, 1, 1, int(seed == 2026))
            assert exits == {{1477: 1, 1901: 0, 2026: 2}[seed]: 1}
            assert samples.setdefault(seed, (cuts, data, exits)) == (cuts, data, exits)
    assert len(set.union(*(x[0] for x in samples.values()))) == 54
    for i, door in ((1477, 1), (1901, 0)):
        seq = [samples[i], samples[i], samples[2026]]
        assert tuple(map(sum, zip(*(x[1] for x in seq), strict=True))) == (9, 3, 3, 1)
        assert sum((x[2] for x in seq), Counter()) == {door: 2, 2: 1}
    print(
        "Nine turns, three replies per side, one joint reply. Door 1 fractions 1 and 0."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
