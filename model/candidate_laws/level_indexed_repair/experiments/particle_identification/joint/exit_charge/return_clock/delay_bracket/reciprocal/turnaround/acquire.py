"""Read one separately driven watch inside both signed-path turnarounds."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
PRIOR, RING, RIM, S, SERVICE, SITES = (
    LAB[k] for k in ("PRIOR", "RING", "RIM", "S", "SERVICE", "SITES")
)


def acquire(width):
    mesh, ids, residents = PRIOR["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    roster, rows = {}, {}

    def words(b, start):
        raw = SERVICE["delta"](b, start)
        for u in map(int, raw):
            peers = (S.chart(u), tuple(names[j] for j in b.priority[ids[u]] if j >= 0))
            assert roster.setdefault(u, peers) == peers
        return raw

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
        p, w = RIM[i + 1 : i + 3]
        d = S.chart(p)[0]
        [g] = set(S.chart(d)) & set(S.chart(w))
        [q] = set(S.chart(w)) - {g, t}
        v = S.chart(q)[0]
        assert len({a, m, t, p, w, d, g, q, v}) == 9
        assert set(S.chart(v)) & {p, m, w, d, g, t} == set()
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
                    raw = words(b, start)
                    if raw:
                        cuts.append(dict(entries=raw, panel=panel(b)))
                assert len(cuts) == 3 * source
                cases = {}
                for early, reverse, muted in [
                    (x, y, 0) for x in (0, 1) for y in (0, 1)
                ] + [(1, 1, 1), (1, 1, 2)]:
                    # All stock admissions below are external instrument work,
                    # after the scored science prefix and fixed across arms.
                    sites = (m, p, t, d, g, w, q, v)
                    bank = S.reserve(b, {ids[u]: 16 for u in sites})
                    S.advance_reserved(bank, {ids[u]: 16 for u in sites}, limit=0)
                    blocks = {}

                    def send(label, u, v):
                        block = []
                        for _ in range(3):
                            block.append(pay(bank, u))
                            if str(v) in block[-1]:
                                assert received(bank, v, u)
                                blocks[label] = block
                                return
                        raise AssertionError("Unreachable direct payee")

                    def ticks(label):
                        block = []
                        for _ in range(2):
                            block.extend(pay(bank, v) for _ in range(3))
                            block.extend(pay(bank, q) for _ in range(3))
                        assert sum(str(w) in raw for raw in block) == 2
                        blocks[label] = block

                    if not source:
                        send("dark service", m, t)
                    send("forward request", t, w)
                    if early:
                        ticks("first early")
                    send("watch to tip", w, t)
                    send("tip to middle", t, m)
                    if received(bank, m, t if muted != 1 else a):
                        send("first answer", m, p)
                        send("reverse request", p, d)
                        send("driver to relay", d, g)
                        send("relay to watch", g, w)
                        if reverse:
                            ticks("second early")
                        send("watch to relay", w, g)
                        send("relay to driver", g, d)
                        send("driver to pilot", d, p)
                        if received(bank, p, d if muted != 2 else m):
                            send("second answer", p, m)
                            send("completion to tip", m, t)
                            send("completion to watch", t, w)
                            if not early:
                                ticks("first late")
                            if not reverse:
                                ticks("second late")
                    cases[f"{early}/{reverse}/{muted}"] = list(blocks.items())
                rows[f"{i}/{route}/{source}"] = dict(
                    opening=opening,
                    baseline=base,
                    admission=admission,
                    cuts=cuts,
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
        "Eight signed and dark preparations, 48 timed or muted histories, physical collars 3 and 6."
    )
