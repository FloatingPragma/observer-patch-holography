"""Acquire the six prepared Level 202 guides and held controls."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
common = runpy.run_path(str(HERE.parent / "acquire.py"))
assemble, record, physical = (common[k] for k in ("assemble", "record", "physical"))
chart = physical.chart


def guides():
    from acquire import Q, SITES

    # Oriented contact search, restricted to the six-edge return T-B-Y-R-P-Z-T.
    def after(u, v):
        ring = chart(u)
        k = ring.index(v)
        return ring[(k + 1) % 3], ring[(k + 2) % 3]

    def clear(*sites):
        return all(not physical.drain(u // 2) for u in sites)

    for u in sorted(SITES - Q.keys()):
        for s in chart(u):
            t, x = after(u, s)
            if s not in Q or t not in Q or x in Q or not clear(*chart(s), *chart(t)):
                continue
            b, z = after(t, u)
            w, y = after(b, t)
            if w not in Q or y in Q or w == s:
                continue
            (end,) = set(chart(w)) - {b} - set(chart(s))
            for p in chart(z):
                for r in chart(y):
                    if r not in chart(p):
                        continue
                    group = [s, u, t, b, w, z, p, r, y, end]
                    if len(set(group)) != len(group) or any(j in Q for j in group[5:]):
                        continue
                    if clear(end, *(v for j in group[:-1] for v in chart(j))):
                        yield group


def exposure(width, priority, fixture, setting, roster):
    s, u, t, b, w, z, p, r, y, end = fixture
    mesh, ids, _ = assemble(width, priority, False)
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    residents = {s, u, b, w, z, p, r, y}
    if setting == "gap":
        residents.remove(p)
    elif setting == "catch":
        residents.remove(w)
    for j in residents:
        stock[ids[j]] = 1
    for j, v in (
        (s, u),
        (u, s),
        (t, b),
        (b, t),
        (w, end),
        (z, p),
        (p, r),
        (r, y),
        (y, b),
    ):
        hand[ids[j]] = (
            chart(j).index(v) + int(j == s or (j == u and setting in ("turn", "four")))
        ) % 3
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    grants = {
        "blank": [],
        "source": [s],
        "pump": [u] * 4,
        "five": [u] * 5,
        "four": [u] * 4,
        "one": [t],
        "two": [t, t],
    }.get(setting, [s] + [u] * 4)
    return record(cold, ids, fixture[:-1], roster, grants)


def run(width, extra):
    fixtures = list(guides())
    assert len(fixtures) == 6
    rosters = [{}, {}]
    cases = {}
    for i, group in enumerate(fixtures):
        for priority, roster in enumerate(rosters):
            for setting in (
                ("five", "four")
                if extra
                else (
                    "blank",
                    "source",
                    "pump",
                    "full",
                    "turn",
                    "gap",
                    "catch",
                    "one",
                    "two",
                )
            ):
                cases[f"{i}/{priority}/{setting}"] = exposure(
                    width, priority, group, setting, roster
                )
    return dict(guides=fixtures, rosters=rosters, cases=cases)


def replay(extra):
    readings = run(4, extra)
    assert readings == run(7, extra)
    raw = json.dumps(readings, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("neutral.json.gz" if extra else "books.json.gz")
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(readings["cases"]),
        "exposures. Bilateral tickets and all price panels agree at both collars.",
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    replay(True)
    replay(False)
