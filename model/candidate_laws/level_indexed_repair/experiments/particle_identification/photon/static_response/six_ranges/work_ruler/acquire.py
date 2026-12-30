"""Acquire the six range columns and the independent pair of receiver prices."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
SMALL_API = runpy.run_path(str(STATIC / "small.py"))
STATIC_API = SMALL_API["API"]
SMALL = SMALL_API["SMALL"]
WORK = runpy.run_path(str(STATIC / "target_work/acquire.py"))
FORWARD = (0, 1, 3)
PURCHASES = {"screened": ((0, 3), 5), "exposed": ((4, 5), 1)}


def mount(level, width):
    source = "books.json.gz" if level == 202 else "small.json.gz"
    with gzip.open(STATIC / source) as f:
        reference = json.load(f)
    if level == 202:
        mesh, ids, _ = STATIC_API["LAB"]["apparatus"](width)
    else:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        ids = {u: u for u in reference["sites"]}
    return mesh, ids, reference


def acquire(level, width, mode):
    mesh, ids, ref = mount(level, width)
    sites, chart, initial = (ref[k] for k in ("sites", "chart", "initial"))
    loc = [ids[u] for u in sites]
    settle = STATIC_API["S"].Settlement
    if mode == "survey":
        return STATIC_API["run_campaign"](
            settle, mesh, ids, sites, chart, initial, {"changed": FORWARD}
        )
    targets, source = PURCHASES[mode]
    stock = np.zeros_like(mesh.stock)
    working = [i for i in range(6) if i not in targets] + [6 + i for i in FORWARD]
    stock[[loc[i] for i in working]] = 1
    hands = np.zeros_like(mesh.hand)
    hands[loc[:12]] = initial

    def shot(source):
        opening = stock.copy()
        if source is not None:
            opening[loc[source]] += 1
        bank = settle(replace(mesh, stock=opening, hand=hands)).advance()
        assert bank.settled
        pages = {
            i: bank.words(site).tobytes().hex()
            for i, site in enumerate(loc)
            if bank.debit[site] + bank.credit[site]
        }
        assert sum(len(words) // 2 for words in pages.values()) == len(bank.tape)
        bids = [WORK["challenge"](bank, ids, sites[t]) for t in targets]
        return bank, [pages, bids]

    _, dark = shot(None)
    seen, shots = set(), []
    active = [loc[i] for i in working]
    start = tuple(hands[active])
    while tuple(hands[active]) not in seen:
        seen.add(tuple(hands[active]))
        bank, record = shot(source)
        shots.append(record)
        hands[active] = bank.hand[active]
    assert tuple(hands[active]) == start
    return dict(dark=dark, shots=shots)


if __name__ == "__main__":
    if (
        not __debug__
        or len(sys.argv) not in (2, 3)
        or sys.argv[1] not in ("survey", *PURCHASES)
        or sys.argv[2:] not in ([], ["--record"])
    ):
        raise SystemExit(
            "Specify survey, screened or exposed. --record creates missing archives."
        )
    mode = sys.argv[1]
    for level in (1, 202):
        data = acquire(level, 4, mode)
        if level == 202:
            assert data == acquire(level, 6, mode)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"{mode}{level}.json.gz"
        if sys.argv[-1] == "--record" and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(mode, level, "matched", flush=True)
