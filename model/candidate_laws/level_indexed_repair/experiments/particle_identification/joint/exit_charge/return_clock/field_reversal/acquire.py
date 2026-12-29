"""Issue reversible currents on the two signed turnarounds and on disjoint face edges."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "acquire.py"))
RING, RIM, S = (RETURN[k] for k in ("RING", "RIM", "S"))
PRIOR = RETURN["PRIOR"]
lab = PRIOR["RING_LAB"]["ring_lab"]["lab"]
face = runpy.run_path(str(HERE.parents[2] / "collective_field/acquire.py"))["face"]
FACES = [[face(RING[k], RIM[k]), face(RIM[k], RING[k])] for k in (2, 5)]
BONDS = [
    (a, b) for f, g in FACES for a, b in ((f[0], f[1]), (f[2], f[3]), (g[5], g[4]))
]
SITES = sorted(set(RING + RIM).union(*(set(f + g) for f, g in FACES)))
ENDPOINTS = [u for edge in BONDS for u in edge]
assert len(set(ENDPOINTS)) == len(ENDPOINTS) == 12
assert set(ENDPOINTS) & set(RING + RIM) == {RING[2], RIM[2], RING[5], RIM[5]}


def geometry(width, sites):
    cover = set(sites)
    for _ in range(width):
        cover |= {v for u in cover for v in S.chart(u)}
    mesh = S.native_map(cover)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    return mesh, ids


def cold(mesh, ids, parked, aims):
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    for u in parked:
        stock[ids[u]] = 1
    for u, v in aims.items():
        hand[ids[u]] = S.chart(u).index(v)
    b = S.Settlement(
        replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert b.settled and not lab["counts"](b).any()
    return b


def fund(bank, ids, grants):
    funds = [ids[u] for u in grants]
    b = S.reserve(bank, funds)
    S.advance_reserved(b, funds, limit=0)
    return b


def issue(bank, ids, senders):
    before = lab["counts"](bank)
    if senders:
        assert lab["mounted"](bank, [ids[u] for u in senders]) == 0
    return lab["delta"](bank, before)


def next_free(bank):
    before = lab["counts"](bank)
    while not bank.settled:
        bank.advance(limit=1)
        frame = lab["delta"](bank, before)
        if frame:
            return frame
    return {}


def panel(bank, ids, sites, roster):
    return PRIOR["PROBE"]["prices"](bank, ids, sites, roster, through_cost=True)


def run(width):
    mesh, ids = geometry(width, SITES)
    roster, cases = {}, {}
    for guide, modes in (
        ("out", ("off", "seam+", "seam-", "remote+", "remote-")),
        ("turn2", ("off", "remote+", "remote-")),
        ("turn5", ("off", "remote+", "remote-")),
    ):
        aims = {u: v for a, b in BONDS for u, v in ((a, b), (b, a))}
        for i in (0, 3):
            aims[RING[i]] = RING[i + 1]
            aims[RING[i + 1]] = RING[i + 2]
            if guide == f"turn{i + 2}":
                aims[RING[i + 2]] = RING[i + 1]
        ready = cold(mesh, ids, [RING[i] for i in (0, 1, 3, 4)], aims)
        for mode in modes:
            funds, field_payers = [], []
            for j, (a, b) in enumerate(BONDS):
                driven = (
                    mode.startswith("seam") if j % 3 == 0 else mode.startswith("remote")
                )
                if driven:
                    payer = a if mode.endswith("+") else b
                    funds.extend((payer, payer))
                    field_payers.append(payer)
                else:
                    funds.extend((a, b))
            for src in ("blank", 0, 3):
                launch = [] if src == "blank" else [RING[src]]
                bank = fund(ready, ids, launch)
                first = issue(bank, ids, launch)
                opening = panel(bank, ids, SITES, roster)
                bank = fund(bank, ids, funds)
                current = issue(bank, ids, field_payers)
                prepared = panel(bank, ids, SITES, roster)
                steps = []
                for _ in range(2):
                    books = next_free(bank)
                    steps.append(
                        dict(books=books, prices=panel(bank, ids, RING + RIM, roster))
                    )
                cases[f"{guide}/{mode}/{src}"] = dict(
                    launch=first,
                    opening=opening,
                    funding=funds,
                    field=current,
                    prepared=prepared,
                    steps=steps,
                )
    return dict(ring=RING, rim=RIM, faces=FACES, roster=roster, cases=cases)


def archive(path, data):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = run(3)
    assert rows == run(6)
    archive(HERE / "books.json.gz", rows)
    print("33 source, blank and preset-guide runs match on both physical collars.")
