"""Keep the original six-grant budget and independently drive each field source."""

import gzip
import json
import runpy
import sys
from dataclasses import replace
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere, chart = FIELD["sphere"], FIELD["chart"]
counts, delta = FIELD["counts"], FIELD["delta"]
survey, price = FIELD["survey"], FIELD["COST"]


def deposit(bank, ids, jobs):
    local = [ids[site] for site in jobs]
    copy = sphere.reserve(bank, local)
    sphere.advance_reserved(copy, local, limit=0)
    return copy


def opening(bare, ids, group, faces, bonds):
    s, u, t, b, _, z, p, r, y, _ = group
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    for site in (s, u, b, z, p, r, y):
        stock[ids[site]] = 1
    for ring in faces:
        for index, site in enumerate(ring):
            hand[ids[site]] = chart(site).index(ring[(index + 1) % len(ring)])
    for site, payee in ((s, u), (u, s), (t, b), (b, t), (z, p), (p, r), (r, y), (y, b)):
        hand[ids[site]] = (chart(site).index(payee) + int(site == s)) % 3
    for left, right in bonds:
        hand[ids[left]] = chart(left).index(right)
        hand[ids[right]] = chart(right).index(left)
    clock, witness = FIELD["CLOCK"], FIELD["WITNESS"]
    hand[ids[clock]] = chart(clock).index(witness)
    return sphere.Settlement(
        replace(
            bare.a, stock=stock, hand=hand, mask=np.zeros_like(stock, dtype=np.uint8)
        )
    ).advance()


def exposure(cold, ids, group, bonds, settings, catcher, reporters):
    s, u, _, _, w, *_ = group
    grants = []
    for sign, (a, b) in zip(settings, bonds, strict=True):
        grants.extend([a, b] if sign == 0 else [a if sign > 0 else b] * 2)
    field = deposit(cold, ids, grants).advance()
    drive = delta(field, counts(cold))
    marker = deposit(field, ids, [FIELD["CLOCK"]] * 2).advance()
    assert marker.settled
    marker_word = delta(marker, counts(field))
    before = {
        "doors": survey(marker, ids, reporters),
        "catcher": price(marker, ids, [catcher]),
    }
    release = deposit(marker, ids, [s, u, u, u, u])
    credit = release.credit[ids[w]]
    frames = []
    arrival = None
    while not release.settled:
        previous = counts(release)
        release.advance(limit=1)
        if words := delta(release, previous):
            frames.append(words)
        if arrival is None and release.credit[ids[w]] > credit:
            arrival = {
                "at": len(frames),
                "doors": survey(release, ids, reporters),
                "w": price(release, ids, [w]),
            }
    assert arrival
    return {
        "grants": grants,
        "drive": drive,
        "marker": marker_word,
        "before": before,
        "frames": frames,
        "arrival": arrival,
        "end": price(release, ids, [catcher]),
    }


def acquire(width, original):
    with gzip.open(HERE.parents[1] / "recurring_charge/books.json.gz", "rt") as stream:
        ref = json.load(stream)
    reporters = ref["reporters"]
    guides, facesets = original["guides"], original["faces"]
    sites = set(reporters).union(*guides, *(set(f + g) for f, g in facesets))
    sites.update([FIELD["CLOCK"], FIELD["WITNESS"]])
    sites |= {v for u in list(sites) for v in chart(u) if not sphere.drain(v // 2)}
    out = []
    for priority in (0, 1):
        bare, ids, roster = FIELD["LAB"]["apparatus"](width, priority, False, sites)
        assert roster == original["runs"][priority]["roster"]
        records = []
        for index, (group, pair) in enumerate(zip(guides, facesets, strict=True)):
            f, g = pair
            bonds = [(f[0], f[1]), (f[3], f[4]), (g[5], g[4])]
            watcher = sorted(set(reporters) | set(f + g))
            cold = opening(bare, ids, group, pair, bonds)
            assert cold.settled
            old = original["runs"][priority]["rows"][index]["off"]
            assert survey(cold, ids, watcher) == old["baseline"]
            blank = exposure(cold, ids, group, bonds, (0, 0, 0), f[2], watcher)
            assert (
                blank["frames"] == old["frames"]
                and blank["drive"] == old["preparation"]
            )
            records.append(
                {
                    f"{a}/{b}": exposure(
                        cold, ids, group, bonds, (a, b, b), f[2], watcher
                    )
                    for a, b in product((-1, 1), repeat=2)
                }
            )
        out.append(records)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record makes a missing archive.")
    with gzip.open(HERE.parent / "books.json.gz", "rt") as stream:
        original = json.load(stream)
    rows = acquire(5, original)
    assert rows == acquire(9, original)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "joint.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "48 joint settings and 12 blank controls replicated on both physical collars."
    )
