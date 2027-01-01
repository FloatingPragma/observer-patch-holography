"""Check the two C comparisons among one to four connected observers.

For two C purchases, pulses 7, 8, 10 and 11 are isolated receipts from 170.
The latter gap equals the earlier plus a strictly positive interval at 170.
The smaller connected comparisons admit rational assignments even when using
the full payment order and all seven singleton pulses at their original ordinals.
"""

from runpy import run_path
from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import pairwise
from gzip import decompress
import json
from hashlib import sha256

R = Path(__file__).resolve().parent
T = run_path(str(R / "trials.py"))
N = T["N"]


def books():
    rows = T["F"]["archive"](R, *T["REG"][2])
    raw = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    src = json.loads(decompress(raw))
    cases = N["read"](
        "third", "d49c281f247fe609e9353ac591e87746316ea340e3ffd83d2d242e3c8da887bf"
    )
    for k in ["C/0-31", "C/12-31"]:
        entry = cases["plain/" + k]
        _, r = T["F"]["disclosed"]("plain/" + k, dict(entry, words={}), src)
        roster = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), roster)
            for u, t in entry["words"].items()
        }
        digest, x, y = rows[k]
        assert (
            digest
            == T["PEER"]["RAW"]["stress"][k][0]
            == sha256(
                json.dumps(w, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
        )
        pair = {"264": x[4:], "131": y[23:]}
        yield k, w, r, pair


def pulses(w, r):
    n = r["start"]["131"][0]
    events = []
    for i, (inc, v) in enumerate(w[131]):
        n += inc
        if inc and v == 170:
            events.append(
                (
                    len(events) + 1,
                    n,
                    (not i or not w[131][i - 1][0])
                    and (i + 1 == len(w[131]) or not w[131][i + 1][0]),
                )
            )
    return events


FITS = json.loads(decompress(Path(__file__).with_name("small.json.gz").read_bytes()))


def setup(w, r, pair):
    ee, *_ = T["inspect"](w, r, pair)
    pulse = [t for t in pulses(w, r) if t[2]]
    adj = defaultdict(set)
    for a, b in ee:
        adj[a[0]].add(b[0])
        adj[b[0]].add(a[0])
    order = []
    for u in adj:
        order.extend(pairwise(sorted({a for e in ee for a in e if a[0] == u})))
    return ee, pulse, adj, order


def run(k, w, r, pair):
    ee, pulse, adj, order = setup(w, r, pair)
    pred, succ, rc, edges = T["PEER"]["TEST"]["register"]((w, r))
    rev = {v: k for k, v in rc.items()}
    assert {(rev[a], rev[b]) for a, b in edges} == set(ee)
    assert [p[:2] for p in pulse] == [
        (7, 49),
        (8, 52),
        (10, 58),
        (11, 61),
        (12, 65),
        (13, 68),
        (14, 73),
    ]
    # The two chains have precisely the same six directed contacts.
    contacts = []
    for i, j, c in [(49, 83, 32), (58, 95, 39)]:
        path = [
            (131, i),
            (96, j),
            (131, i + 1),
            (168, c),
            (131, i + 2),
            (170, 40 if i == 49 else 47),
        ]
        path_edges = list(pairwise(path)) + [
            ((170, 40 if i == 49 else 49), (131, i + 3))
        ]
        assert all(e in ee for e in path_edges)
        contacts.append(Counter((u, v) for (u, _), (v, _) in path_edges))
    assert contacts[0] == contacts[1]
    assert ((170, 40), (131, 52)) in ee and ((170, 49), (131, 61)) in ee
    assert rc[170, 47][1] < rc[170, 49][1]
    # Keep causal precedence even along paths outside the selected readers.
    neigh = {131} | adj[131] | set.union(*(adj[v] for v in adj[131]))
    ends = {a for a in rev.values() if a[0] in neigh}
    assert all((131, n) in ends for _, n, _ in pulse)
    for a in ends:
        seen = set()
        todo = list(pred[rc[a]])
        before = {}
        for p in todo:
            if p in seen:
                continue
            seen.add(p)
            if p in rev and rev[p] in ends:
                b = rev[p]
                before[b[0]] = max(b[1], before.get(b[0], 0))
            todo.extend(pred[p])
        order.extend([((u, i), a) for u, i in before.items()])
    order = list(set(order))
    todo = {frozenset({131})}
    for z in range(1, 4):
        assert len(todo) == (1, 3, 9)[z - 1]
        for n in todo:
            x = {
                tuple(j) if isinstance(j, list) else j: Fraction(a, b)
                for j, a, b in FITS.pop(k + str(sorted(n)))
            }
            assert x["clock"] > 0
            assert all(
                x[b] - x[a] == x["d", a[0], b[0]] > 0
                for a, b in ee
                if a[0] in n and b[0] in n
            )
            assert all(x[b] > x[a] for a, b in order if a[0] in n and b[0] in n)
            assert all(
                x[131, j] - x[131, 49] == (i - 7) * x["clock"] for i, j, _ in pulse
            )
        print(k, z, len(todo), "connected reader sets verified")
        todo = {n | {u} for n in todo for u in set.union(*(adj[i] for i in n)) - n}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for k, w, r, pair in books():
        run(k, w, r, pair)
    assert not FITS
