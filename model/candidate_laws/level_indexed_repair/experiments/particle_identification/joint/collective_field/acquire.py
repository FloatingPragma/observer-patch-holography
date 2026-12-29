"""Reverse native currents on two calibrated faces before a collective release."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
OLD = runpy.run_path(str(PI / "charge/transfer/second/run.py"))
LAB = runpy.run_path(str(PI / "joint/recurring_charge/acquire.py"))
COST = runpy.run_path(str(PI / "joint/target_sign/transport/charging/acquire.py"))[
    "price"
]
chart, sphere = OLD["chart"], OLD["physical"]
counts, delta, survey = (LAB[k] for k in ("counts", "delta", "inventory"))
CLOCK, WITNESS = 32670793, 32670798
FIELDS = ("off", "seam+", "seam-", "remote+", "remote-")


def face(a, b):
    path = [a, b]
    while len(path) <= 6:
        row = chart(path[-1])
        v = row[(row.index(path[-2]) + 1) % 3]
        if v == a:
            assert len(path) == 6
            return path
        path.append(v)
    raise AssertionError("Not a hexagon")


def exposure(bare, ids, group, reporters, faces, setting):
    s, u, t, b, w, z, p, r, y, e = group
    f, g = faces
    bonds = [(w, e), (f[3], f[4]), (g[5], g[4])]
    endpoints = {v for edge in bonds for v in edge}
    assert len(endpoints) == 6 and endpoints.intersection(group) == {w, e}
    stock = np.zeros_like(bare.a.stock)
    for j in (s, u, b, z, p, r, y):
        stock[ids[j]] = 1
    hand = np.zeros_like(bare.a.hand)
    # Use a working face contact at each otherwise idle face reporter.
    for ring in faces:
        for k, j in enumerate(ring):
            hand[ids[j]] = chart(j).index(ring[(k + 1) % 6])
    for j, v in ((s, u), (u, s), (t, b), (b, t), (z, p), (p, r), (r, y), (y, b)):
        hand[ids[j]] = (chart(j).index(v) + int(j == s)) % 3
    for a, c in bonds:
        hand[ids[a]] = chart(a).index(c)
        hand[ids[c]] = chart(c).index(a)
    hand[ids[CLOCK]] = chart(CLOCK).index(WITNESS)
    cold = sphere.Settlement(
        replace(
            bare.a, stock=stock, hand=hand, mask=np.zeros_like(stock, dtype=np.uint8)
        )
    ).advance()
    assert cold.settled and not counts(cold).any()
    sites = sorted(set(f + g) | set(reporters))
    (other_catcher,) = set(chart(g[4])) - {g[3], g[5]}
    work = sorted(set(group) | endpoints | {f[2], other_catcher})

    def snapshot(bank):
        return dict(doors=survey(bank, ids, sites), work=COST(bank, ids, work))

    def add(bank, grants):
        hold = [ids[j] for j in grants]
        cp = sphere.reserve(bank, hold)
        sphere.advance_reserved(cp, hold, limit=0)
        return cp

    field = []
    for k, (a, c) in enumerate(bonds):
        active = (k == 0 and setting.startswith("seam")) or (
            k > 0 and setting.startswith("remote")
        )
        field += ([a if setting.endswith("+") else c] * 2) if active else [a, c]
    bank = add(cold, field)
    bank.advance()
    assert bank.settled
    prep = delta(bank, counts(cold))
    marker = add(bank, [CLOCK, CLOCK])
    marker.advance()
    assert marker.settled
    closing = delta(marker, counts(bank))
    bank = marker
    prepared = snapshot(bank)
    launch = add(bank, [s, u, u, u, u])
    first_count = int(bank.credit[ids[w]])
    frames = []
    cuts = {}
    while not launch.settled:
        prev = counts(launch)
        before = int(launch.credit[ids[w]])
        debits = int(launch.debit[ids[w]])
        launch.advance(limit=1)
        if paid := delta(launch, prev):
            frames.append(paid)
        if before == first_count and launch.credit[ids[w]] > before:
            assert "arrival" not in cuts
            cuts["arrival"] = dict(at=len(frames), panel=snapshot(launch))
        if launch.debit[ids[w]] > debits and "emission" not in cuts:
            cuts["emission"] = dict(at=len(frames), panel=snapshot(launch))
    assert set(cuts) == {"arrival", "emission"}
    return dict(
        field=field,
        baseline=survey(cold, ids, sites),
        preparation=prep,
        closing=closing,
        prepared=prepared,
        frames=frames,
        cuts=cuts,
        end=snapshot(launch),
    )


def run(width):
    with gzip.open(PI / "joint/recurring_charge/books.json.gz", "rt") as stream:
        reporters = json.load(stream)["reporters"]
    guides = list(OLD["guides"]())
    assert len(guides) == 6
    faces = [[face(v[4], v[-1]), face(v[-1], v[4])] for v in guides]
    all_sites = set(reporters).union(*guides, *(set(f + g) for f, g in faces))
    all_sites.update((CLOCK, WITNESS))
    # Include surrounding stations in the readout roster, including every recipient.
    all_sites |= {
        v for u in tuple(all_sites) for v in chart(u) if not sphere.drain(v // 2)
    }
    runs = []
    for priority in range(2):
        bare, ids, roster = LAB["apparatus"](width, priority, False, all_sites)
        rows = [
            {
                setting: exposure(bare, ids, group, reporters, ff, setting)
                for setting in FIELDS
            }
            for group, ff in zip(guides, faces, strict=True)
        ]
        runs.append(dict(roster=roster, rows=rows))
    return dict(guides=guides, faces=faces, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    records = run(5)
    assert records == run(9)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("60 crossed preparations agree on both collars.")
