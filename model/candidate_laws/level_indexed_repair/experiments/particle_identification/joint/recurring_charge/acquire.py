"""Release one grant and interrogate separate copies of its actual paid prefixes."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MATCH = HERE.parents[1] / "matter/signed/repeated_incidence/matched_probe"
lab = runpy.run_path(str(MATCH / "acquire.py"))
sphere, mounted, counts, delta, inventory = (
    lab[k] for k in ("sphere", "mounted", "counts", "delta", "inventory")
)
PLUS, ZERO, D, N = 32676884, 32676874, 32676891, 32676894
C, A, V, H, GAP, B = 32676893, 32676882, 32674317, 32674328, 32674307, 32676868
G, W = 32676889, 32676876
FIRST = {PLUS: D, ZERO: D, D: N, N: C, C: A, A: V, V: H, H: GAP, GAP: B, B: C, G: W}


def apparatus(width, priority, gap, reporters):
    active = set(reporters) | set(FIRST) | {W}
    cover = active.copy()
    for _ in range(width):
        cover |= {v for u in cover for v in sphere.chart(u)}
    mesh = sphere.native_map(cover)
    ids = {2 * h + j: 2 * i + j for i, h in enumerate(mesh.names) for j in (0, 1)}
    stock, hand = np.zeros_like(mesh.stock), mesh.hand.copy()
    for u in active - {G, W} - ({GAP} if gap else set()):
        stock[ids[u]] = 1
    for u, v in FIRST.items():
        hand[ids[u]] = sphere.chart(u).index(v)
    order = mesh.priority.copy() if priority else np.sort(mesh.near, axis=1)
    order[order == mesh.sink] = -1
    names = {i: v for v, i in ids.items()}
    roster = {}
    for u in active | {
        v for t in active for v in sphere.chart(t) if not sphere.drain(v // 2)
    }:
        doors = list(sphere.chart(u))
        payers = [names[int(k)] for k in order[ids[u]] if k >= 0]
        assert set(payers) == {v for v in doors if not sphere.drain(v // 2)}
        for j, v in enumerate(doors):
            assert mesh.near[ids[u], j] == (
                mesh.sink if sphere.drain(v // 2) else ids[v]
            )
        roster[str(u)] = [doors, payers]
    cold = sphere.Settlement(
        replace(mesh, stock=stock, hand=hand, priority=order)
    ).advance()
    assert cold.settled and not counts(cold).any()
    return cold, ids, roster


def challenge(bank, ids, site):
    i = ids[site]
    cp = sphere.reserve(bank, [i, i])
    attempts = []
    for cost in range(3):
        if cost:
            sphere.advance_reserved(cp, [i], limit=0)
        before = counts(cp)
        status = int(mounted(cp, [i]))
        attempts.append(dict(status=status, books=delta(cp, before)))
        if status == 0:
            return attempts
        assert status == 8
    raise AssertionError(site)


def exposure(cold, ids, source, reporters):
    grants = [] if source is None else [ids[source]]
    bank = sphere.reserve(cold, grants)
    sphere.advance_reserved(bank, grants, limit=0)
    frames, assays = [], {}
    while not bank.settled:
        before = counts(bank)
        old_c, old_d = bank.credit[ids[C]], bank.credit[ids[D]]
        bank.advance(limit=1)
        if frame := delta(bank, before):
            frames.append(frame)
        if old_c < bank.credit[ids[C]] or old_d < bank.credit[ids[D]]:
            assays[len(frames)] = inventory(bank, ids, reporters)
    assays[len(frames)] = inventory(bank, ids, reporters)
    return dict(
        grants=[] if source is None else [source],
        frames=frames,
        assays=assays,
        task=challenge(bank, ids, G),
        late=challenge(bank, ids, A),
    )


def run(width):
    old = json.load(gzip.open(MATCH / "books.json.gz"))
    panels = []
    for priority in (0, 1):
        for gap in (False, True):
            cold, ids, roster = apparatus(width, priority, gap, old["reporters"])
            panels.append(
                dict(
                    priority=priority,
                    gap=gap,
                    roster=roster,
                    cases={
                        k: exposure(cold, ids, z, old["reporters"])
                        for k, z in [
                            ("blank", None),
                            ("plus", PLUS),
                            ("zero", ZERO),
                            ("gate", G),
                            ("merge", D),
                        ]
                    },
                )
            )
    return dict(reporters=old["reporters"], support=old["support"], panels=panels)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("20 openings, both physical collars match.")
