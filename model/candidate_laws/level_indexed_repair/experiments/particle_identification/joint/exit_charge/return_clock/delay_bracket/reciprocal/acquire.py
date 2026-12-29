"""Acquire two alternating inquiries on one continuing signed-return bank."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "outer_acquire.py"))
PRIOR, RING, RIM, S, SERVICE = (
    PARENT[k] for k in ("PRIOR", "RING", "RIM", "S", "SERVICE")
)
SITES = (*RING, *RIM)


def acquire(width):
    mesh, ids, residents = PRIOR["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    roster, rows = {}, {}

    def words(b, start):
        entries = SERVICE["delta"](b, start)
        for u in map(int, entries):
            peers = (S.chart(u), tuple(names[j] for j in b.priority[ids[u]] if j >= 0))
            assert roster.setdefault(u, peers) == peers
        return entries

    def pay(b, u):
        start = SERVICE["counts"](b)
        assert SERVICE["mounted"](b, [ids[u]]) == 0
        return words(b, start)

    def received(b, u, v):
        word = int(b.words(ids[u])[-1])
        return 3 <= word <= 5 and b.priority[ids[u], word - 3] == ids[v]

    def panel(b):
        return PRIOR["PROBE"]["prices"](b, ids, SITES, roster, through_cost=True)

    for i in (0, 3):
        a, m, t = RING[i : i + 3]
        p = RIM[i + 1]
        d = S.chart(p)[0]
        for route in ("return", "divert"):
            h = np.zeros_like(mesh.hand)
            stock = residents.copy()
            stock[ids[m]] = 0
            for j, u in enumerate(RING):
                aim = RING[(j + (1 if j % 3 < 2 else -1)) % 6]
                if j == i + 2 and route == "divert":
                    aim = RIM[j]
                h[ids[u]] = S.chart(u).index(aim)
            h[ids[p]] = S.chart(p).index(m)
            h[ids[d]] = S.chart(d).index(p)
            cold = S.Settlement(replace(mesh, stock=stock, hand=h)).advance()
            for source in (0, 1):
                b = S.reserve(cold, {ids[d]: 2, ids[p]: 1, ids[a]: source})
                S.advance_reserved(b, {ids[d]: 2, ids[p]: 1}, limit=0)
                opening = [pay(b, d), pay(b, p)]
                assert received(b, m, p)
                S.advance_reserved(b)
                assert b.settled
                base = panel(b)
                S.advance_reserved(b, {ids[a]: source}, limit=0)
                admission = panel(b)
                cuts = []
                while not b.settled and len(cuts) < 3:
                    start = SERVICE["counts"](b)
                    b.advance(limit=1)
                    entries = words(b, start)
                    if entries:
                        cuts.append(dict(entries=entries, panel=panel(b)))
                assert len(cuts) == 3 * source
                # Release the delayed answer to the opening inquiry. Its last
                # payment is also the reverse inquiry seen at the pilot.
                first = []
                for _ in range(3):
                    start = SERVICE["counts"](b)
                    code = SERVICE["mounted"](b, [ids[m]])
                    extra = int(code == 8)
                    if extra:
                        b = S.reserve(b, [ids[m]])
                        S.advance_reserved(b, [ids[m]], limit=0)
                        assert SERVICE["mounted"](b, [ids[m]]) == 0
                    else:
                        assert code == 0
                    first.append([extra, words(b, start)])
                    if str(p) in first[-1][1]:
                        break
                assert received(b, p, m)
                cases = {}
                for n, early, expected in [
                    (1, 1, m),
                    (1, 0, m),
                    (3, 3, m),
                    (3, 0, m),
                    (3, 3, d),
                ]:
                    # A failed last-payer gate issues no answer. The driver
                    # still receives its full matched budget.
                    answer = received(b, p, expected)
                    tail = S.reserve(b, {ids[d]: 3 * n, ids[p]: 2})
                    S.advance_reserved(tail, {ids[p]: 2}, limit=0)

                    def turns(count):
                        out = []
                        for _ in range(count):
                            S.advance_reserved(tail, {ids[d]: 3}, limit=0)
                            out.extend(pay(tail, d) for _ in range(3))
                        return out

                    before = turns(early)
                    reverse = [pay(tail, p) for _ in range(3)] if answer else []
                    if answer:
                        assert received(tail, m, p)
                    after = turns(n - early)
                    assert not tail.remaining
                    cases[f"{n}/{early}/{int(expected == m)}"] = dict(
                        requested=expected, before=before, answer=reverse, after=after
                    )
                rows[f"{i}/{route}/{source}"] = dict(
                    opening=opening,
                    baseline=base,
                    admission=admission,
                    cuts=cuts,
                    ack1=first,
                    cases=cases,
                )
    return json.dumps(
        dict(roster=roster, rows=rows), sort_keys=True, separators=(",", ":")
    ).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = acquire(3)
    assert raw == acquire(6)
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Reproduced eight original signed/source-off prefixes and forty reciprocal controls on both collars."
    )
