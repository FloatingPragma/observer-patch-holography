"""Let an independently funded rotor and one science grant run together without appointed service."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FACE = run_path(str(HERE.parents[2] / "acquire.py"))
S, RING, RIM = (FACE[k] for k in ("sphere", "ring", "rim"))
SERVICE = run_path(
    str(HERE.parents[4] / "photon/static_response/mass_support/one_grant/acquire.py")
)["SERVICE"]
MOUNTS = (("even", 32676872, 32676961), ("odd", 32670729, 32670816))
OPENINGS = ((0, 2, 0, 2, 0, 0), (0, 2, 2, 2, 0, 0))


def acquire(width):
    collar = set(RING + RIM)
    for _ in range(width):
        collar.update(v for u in tuple(collar) for v in S.chart(u))
    mesh = S.native_map(collar)
    names = {
        i: 2 * t + j
        for k, t in enumerate(mesh.names)
        for j, i in ((0, 2 * k), (1, 2 * k + 1))
    }
    ids = {u: i for i, u in names.items()}
    rows = {}
    charts = []
    for pr in (0, 1):
        priority = mesh.priority.copy() if pr else np.sort(mesh.near, axis=1)
        priority[priority == mesh.sink] = -1
        roster = {}
        charts.append(roster)

        def pages(b, cut=None):
            if cut is None:
                cut = np.zeros_like(b.credit)
            raw = {}
            for i in np.flatnonzero(b.credit + b.debit != cut):
                u = names[int(i)]
                roster[str(u)] = [
                    list(S.chart(u)),
                    [names[int(v)] for v in priority[i] if v >= 0],
                ]
                raw[str(u)] = b.words(i)[int(cut[i]) :].tobytes().hex()
            return raw

        def bids(b):
            out = {}
            for u in RING:
                i = ids[u]
                cp = S.reserve(b, [i])
                cut = cp.credit + cp.debit
                status = SERVICE["mounted"](cp, [i])
                assert status in (0, 8)
                if status:
                    assert not pages(cp, cut)
                    S.advance_reserved(cp, [i], limit=0)
                    assert SERVICE["mounted"](cp, [i]) == 0
                out[str(u)] = [status, pages(cp, cut)]
            return out

        for opening in OPENINGS:
            hand = np.zeros_like(mesh.hand)
            hand[[ids[u] for u in RING]] = opening
            for name, motor, watcher in MOUNTS:
                m, c = ids[motor], ids[watcher]
                mark = 3 + list(priority[c]).index(m)
                stock = np.zeros_like(mesh.stock)
                stock[[ids[u] for u in RING] + [m]] = 1
                cold = S.Settlement(
                    replace(
                        mesh,
                        priority=priority,
                        stock=stock,
                        hand=hand.copy(),
                        mask=np.zeros_like(mesh.mask),
                    )
                ).advance()
                assert cold.settled and not (cold.debit + cold.credit).any()

                def ticks(b):
                    return int(np.count_nonzero(b.words(c) == mark))

                def until(b, goal):
                    while ticks(b) < goal:
                        assert not b.settled
                        b.advance(limit=1)
                    assert ticks(b) == goal

                for src in (None, RING[1], RING[3]):
                    budget = {m: 18}
                    if src is not None:
                        budget[ids[src]] = 1
                    bank = S.reserve(cold, budget)
                    S.advance_reserved(bank, {m: 18}, limit=0)
                    until(bank, 1)
                    if src is not None:
                        S.advance_reserved(bank, [ids[src]], limit=0)
                    panels = []
                    for g in (1, 2, 3):
                        until(bank, g)
                        panels.append(dict(words=pages(bank), bids=bids(bank)))
                    bank.advance()
                    assert bank.settled and not bank.remaining
                    tag = f"{pr}/{''.join(map(str, opening))}/{name}/{src}"
                    rows[tag] = dict(
                        panels=panels,
                        final=pages(bank),
                        collector=int(bank.stock[mesh.sink]),
                    )
    return dict(priorities=charts, rows=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = acquire(8)
    assert result == acquire(10)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both bounded Level 202 collars reproduce the released flights, clock books and terminal bids."
    )
