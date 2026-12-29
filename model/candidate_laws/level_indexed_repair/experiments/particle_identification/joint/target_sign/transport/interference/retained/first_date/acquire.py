"""Ask O and B for T's signed preparation from the original in their own books."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "acquire.py"))
T, A, B, O, Z = (prior[k] for k in ("T", "A", "B", "RECEIVER", "Z"))
PI, lab, post, sphere = (prior[k] for k in ("PI", "lab", "post", "sphere"))
pages = runpy.run_path(str(PI / "joint/prong_bearings/catchers/incidence/order.py"))["originals"]
V, Q = 32676988, 32676874
LABELS = ((1, 2, 4, 8), (16, 8, 2, 1), (2, 4, 8, 16), (1, 2, 0, 8), (1, 2, 4, 0))


def run(bare, ids, reporters, role, x, labels, flip, reverse):
    sides = {T: O, V: A, Q: B}
    for donor in (A, B):
        doors = sphere.chart(donor)
        sides[donor] = doors[(doors.index(T) + 1) % 3]
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    mask = np.zeros_like(bare.a.mask)
    stock[[ids[A], ids[B]]] = 1
    for u, v in sides.items():
        hand[ids[u]] = sphere.chart(u).index(v)
    for u, bit in zip((V, T, O, Q), labels, strict=True):
        mask[ids[u]] = bit
    cold = sphere.Settlement(replace(bare.a, stock=stock, hand=hand, mask=mask)).advance()
    assert cold.settled and not lab["counts"](cold).any()
    live = role != "direct"
    grants = [T] * (3 if live else 4 + x)
    active = []
    for u, enabled in ((A, x > 0), (B, x >= 0)):
        if enabled and live:
            active.append(u)
            grants += [u] * 3
        else:
            grants.extend(v for v in sphere.chart(u) if v != T)
    grants.extend([Z] * (9 - len(grants)))
    bank = post(cold, ids, grants)
    start = lab["counts"](bank)
    for u in active:
        assert lab["mounted"](bank, [ids[u]] * 2) == 0
    release = [prior["attempt"](bank, ids, u) for u in ((B, A) if flip else (A, B))]
    extra = [V, A, A, Q]
    if role in ("local", "park"):
        extra += [T if role == "local" else Z] * 3
    bank = post(bank, ids, extra)
    assert lab["mounted"](bank, [ids[u] for u in (V, A, A, A, Q)]) == 0
    before = lab["delta"](bank, start)
    readings = [prior["panel"](bank, ids, reporters)]
    issues = []
    for _ in range(2):
        issues.append(prior["attempt"](bank, ids, T))
        readings.append(prior["panel"](bank, ids, reporters))
    originals = pages(bank)
    cut = lab["counts"](bank)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.credit[0] and not bank.credit[bank.a.bea]
    return dict(role=role, level=x, labels=labels, flip=flip, grants=grants, extra=extra,
                before=before, release=release, issues=issues, panels=readings,
                pages=originals, tail=lab["delta"](bank, cut), settled=pages(bank))


def acquire(width, reverse):
    prev = prior["base"]["read"](PI / "joint/recurring_charge/books.json.gz")
    reporters = prev["reporters"]
    panels = []
    for priority in (0, 1):
        bare, ids, roster = lab["apparatus"](width, priority, False, set(reporters) | {32676991, 32670733})
        cases = product(("live", "direct", "local", "park"), (-1, 0, 1), LABELS, (0, 1))
        rows = [run(bare, ids, reporters, *args, reverse) for args in cases]
        panels.append(dict(priority=priority, roster=roster, runs=rows))
    return panels


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    records = acquire(5, False)
    assert records == acquire(9, True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if args.record:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All 240 sign exposures replay at widths five and nine.")
