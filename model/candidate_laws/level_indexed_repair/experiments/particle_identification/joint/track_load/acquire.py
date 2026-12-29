"""Acquire free passage, absorption and one-unit substitution on six signed guides."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
FIELD = runpy.run_path(str(PI / "joint/collective_field/acquire.py"))
OLD, LAB, COST, chart, sphere = (
    FIELD[k] for k in ("OLD", "LAB", "COST", "chart", "sphere")
)
counts, delta, survey = (LAB[k] for k in ("counts", "delta", "inventory"))
OFFICE = 32670793


def outside(group):
    p, r = group[6:8]
    options = [list(reversed(FIELD["face"](p, r)[2:])), FIELD["face"](r, p)[2:]]
    (extra,) = [path for path in options if set(path).isdisjoint(group)]
    assert all(b in chart(a) for a, b in zip([p] + extra, extra + [r]))
    return extra


def fund(bank, ids, sites):
    grants = [ids[j] for j in sites]
    cp = sphere.reserve(bank, grants)
    sphere.advance_reserved(cp, grants, limit=0)
    return cp


def exposure(bare, ids, reporters, group, extra, office, long, gap, blank):
    s, u, t, b, w, z, p, r, y, e = group
    load = extra[1]
    stock = np.zeros_like(bare.a.stock)
    residents = {s, u, b, w, z, p, r, y, *extra}
    if gap:
        residents.remove(load)
        residents.add(office[0])
    for j in residents:
        stock[ids[j]] = 1
    hand = np.zeros_like(bare.a.hand)
    first = {s: u, u: s, t: b, b: t, w: e, z: p, p: extra[0] if long else r, r: y, y: b}
    first.update(zip(extra, extra[1:] + [r]))
    for j, v in first.items():
        hand[ids[j]] = (chart(j).index(v) + int(j == s)) % 3
    bank = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert bank.settled and not counts(bank).any()

    def panel(bank):
        return dict(
            doors=survey(bank, ids, reporters),
            work=COST(bank, ids, sorted({t, b, w, e, p, *extra})),
        )

    opening = panel(bank)
    grants = office[2:] if blank else [s, u, u, u, u]

    def perform(cp, start):
        words = []
        cuts = {}
        for _ in range(100):
            if cp.settled:
                break
            old = counts(cp)
            credits = [int(cp.credit[ids[j]]) for j in (t, load, w)]
            cp.advance(limit=1)
            if not (frame := delta(cp, old)):
                continue
            words.append(frame)
            for j, k, tag, c in zip((t, load, w), (2, 1, 1), ("T", "L", "W"), credits):
                if c < k == cp.credit[ids[j]]:
                    cuts[tag] = dict(at=len(words), panel=panel(cp))
        assert cp.settled
        return dict(grants=start, frames=words, cuts=cuts, closing=panel(cp))

    bank = fund(bank, ids, grants)
    base = perform(bank, grants)
    repairs = {}
    if long and gap and not blank:
        for tag, dst in (("replace", load), ("park", office[1])):
            repairs[tag] = perform(fund(bank, ids, [dst]), [dst])
    return dict(opening=opening, science=base, repairs=repairs)


def run(width):
    with gzip.open(PI / "joint/recurring_charge/books.json.gz", "rt") as stream:
        ref = json.load(stream)
    guides = list(OLD["guides"]())
    detours = [outside(g) for g in guides]
    used = set().union(*guides, *detours)
    candidates = {OFFICE}
    for _ in range(3):
        candidates |= {v for u in candidates for v in chart(u)}
    office = sorted(
        j
        for j in candidates - used
        if j not in ref["reporters"] and not sphere.drain(j // 2)
    )[:7]
    assert len(office) == 7 and len(guides) == 6
    sites = used | set(office) | set(ref["reporters"])
    runs = []
    for priority in (0, 1):
        bare, ids, roster = LAB["apparatus"](width, priority, False, sites)
        arms = []
        for g, extra in zip(guides, detours, strict=True):
            arms.append(
                {
                    f"{route}/{mode}": exposure(
                        bare,
                        ids,
                        ref["reporters"],
                        g,
                        extra,
                        office,
                        route == "long",
                        mode == "vacant",
                        mode == "off",
                    )
                    for route in ("short", "long")
                    for mode in ("pass", "vacant", "off")
                }
            )
        runs.append(dict(roster=roster, arms=arms))
    return dict(guides=guides, detours=detours, office=office, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    records = run(5)
    assert records == run(9)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("72 original exposures and 24 continuations agree at both collars.")
