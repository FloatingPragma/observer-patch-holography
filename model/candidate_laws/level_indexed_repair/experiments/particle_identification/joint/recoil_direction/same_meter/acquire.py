"""Price the same three tasks at the same reciprocal probe origin on every cut."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere, counts, delta, original, G, L, R = (
    parent[k] for k in ("sphere", "counts", "delta", "old", "G", "L", "R")
)


def first_payment(bank):
    while not bank.settled:
        before = counts(bank)
        bank.advance(limit=1)
        if frame := delta(bank, before):
            return frame
    return None


def task(bank, ids, site, target):
    index = ids[site]
    copy = sphere.reserve(bank, [index] * 3)
    attempts = []
    grants = 0
    while True:
        before = counts(copy)
        status = int(original["mounted"](copy, [index]))
        words = delta(copy, before)
        attempts.append([status, words])
        if status == 8:
            assert grants < 3 and not words
            sphere.advance_reserved(copy, [index], limit=0)
            grants += 1
        else:
            assert status == 0 and len(words) == 2
            if str(target) in words:
                return attempts


def shot(bare, ids, reporters, source, j):
    stock, hand = bare.a.stock.copy(), bare.a.hand.copy()
    for u in (L, R):
        stock[ids[u]] = 1
        hand[ids[u]] = sphere.chart(u).index(G)
    hand[ids[G]] = sphere.chart(G).index(j)
    cold = sphere.Settlement(replace(bare.a, stock=stock, hand=hand)).advance()
    assert cold.settled and not counts(cold).any()
    grant = [] if source is None else [ids[source]]
    bank = sphere.reserve(cold, grant)
    sphere.advance_reserved(bank, grant, limit=0)
    flight = []
    while frame := first_payment(bank):
        flight.append(frame)

    def panel(current):
        return [task(current, ids, j, v) for v in sphere.chart(j)]

    assay = original["inventory"](bank, ids, reporters)
    panels = {"pregrant": panel(bank)}
    probe = sphere.reserve(bank, [ids[j]])
    sphere.advance_reserved(probe, [ids[j]], limit=0)
    panels["funded"] = panel(probe)
    events = []
    for stage in ("issued", "returned", "after"):
        if frame := first_payment(probe):
            events.append(frame)
        panels[stage] = panel(probe)
    return dict(flight=flight, assay=assay, probe=events, panels=panels)


def run(width):
    with gzip.open(parent["ORIGINAL"] / "books.json.gz") as stream:
        reporters = json.load(stream)["reporters"]
    cases = {}
    for priority in (0, 1):
        bank, ids, _ = original["apparatus"](width, priority, False, reporters)
        for j in (L, R):
            cases[f"{priority}/{j}"] = {
                name: shot(bank, ids, reporters, source, j)
                for name, source in (
                    ("plus", original["PLUS"]),
                    ("zero", original["ZERO"]),
                    ("direct", G),
                    ("blank", None),
                )
            }
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record writes a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Sixteen preparations and all 240 task challenges agree on both physical collars."
    )
