"""Test the inverse placement calculation on new Level 3 openings."""

import argparse
from hashlib import sha256
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "seal.py"))
SITES = (224, 268, 274, 286, 392, 394, 400, 404, 526, 534, 538)


def arrangements(level):
    if level == 2:
        return ((44, 50, 62, 110, 118, 122, 136, 138, 144, 146, 148),
                (166, 188, 224), (256, 260, 274))
    t = 2*4**level
    return ((t+12, t+18, t+30, 3*t+14, 3*t+22, 3*t+26, 4*t+8, 4*t+10, 4*t+16, 4*t+18, 4*t+20),
            (48, 102, 124), (2*t+96, 2*t+100, 2*t+114))


def late_sites(level):
    xs, ys, qs = arrangements(level)
    for i, x in enumerate(xs):
        yield (x, ys[i % 3], qs[i//3 % 3])


def orders(a, shuffled, seed=2941):
    if not shuffled:
        a.priority[257] = [0, 512, 262]
        return
    rng = Random(seed)
    for u in np.flatnonzero(a.active):
        payers = [int(x) for x in a.priority[u] if x >= 0]
        rng.shuffle(payers)
        a.priority[u, :len(payers)] = payers


def normalised(a, b):
    """Erase labels. Sort only within one intake at one home."""
    data = b.tape & 7
    first = np.zeros(len(data)+1, dtype=bool)
    first[b.start] = True
    for u in np.flatnonzero(a.active):
        payers = a.priority[u].tolist()
        keys = sorted(x for x in payers if x >= 0)
        table = bytes([0, 1, 2]+[3+keys.index(x) if x >= 0 else 6 for x in payers])
        segment = data[b.start[u]:b.start[u+1]]
        segment[:] = np.frombuffer(segment.tobytes().translate(table + bytes(250)), dtype=np.uint8)
    # Adjacent comparisons sort the at most three incoming payers.
    can_swap = (data[:-1] >= 3) & (data[1:] >= 3) & ~first[1:-1]
    assert not np.any(can_swap[:-2] & can_swap[1:-1] & can_swap[2:])
    for parity in (0, 1, 0):
        left = data[parity:-1:2]
        right = data[parity+1::2]
        swap = can_swap[parity::2] & (left > right)
        left[swap], right[swap] = right[swap], left[swap]
    digest = sha256(memoryview(b.start).cast("B"))
    digest.update(memoryview(data))
    return digest.hexdigest()


def capture(a, sites, reverse, projections):
    b = LAB["OPEN"]["P"].Settlement(a)
    while b.credit[a.bea] < 18 and not b.settled:
        b.advance(limit=1, reverse=reverse)
    assert b.credit[a.bea] == 18
    page = int(b.page[a.bea, 0])
    b.advance(reverse=reverse)
    exact = sha256(memoryview(b.start).cast("B"))
    exact.update(memoryview(b.tape & 7))
    code = exact.hexdigest()
    if projections is None:
        return dict(LAB["LAB"]["evidence"](a, sites, b), page=page, traffic=code)
    if code not in projections:
        projections[code] = normalised(a, b)
    return dict(LAB["LAB"]["evidence"](a, sites, b), page=page, normal=projections[code])


def collect(late):
    records = {}
    for trial in ((2, 3, 4) if late else (0, 1)):
        level = trial if late else 3
        projections, rows = None if late else {}, {}
        places = late_sites(level) if late else ((370, site, 368) for site in SITES)
        for x, y, q in places:
            for left, right in ((0, 0), (0, 1), (1, 0), (1, 1)):
                a, sites = LAB["prepare"](level, 0, left, right, True, 613, True)
                a.mask[:] = 0
                a.sources[:3] = [x, y, q]
                assert len(set(a.sources)) == 5 and a.active[a.sources].all()
                a.mask[a.sources] = [1, 2, 4, 8, 16]
                orders(a, trial, 1827+level if late else 2941)
                row = capture(a, sites, False, projections)
                assert capture(a, sites, True, projections) == row
                rows[f"{x if late else y}/{left}/{right}"] = row
        chart = {str(h): [a.near[h].tolist(), a.priority[h].tolist()] for h in sites}
        records[str(trial)] = dict(chart=chart, rows=rows)
        print(trial, len(rows), flush=True)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--late", action="store_true")
    args = parser.parse_args()
    path = HERE / ("late_page.json.gz" if args.late else "page_count.json.gz")
    LAB["LAB"]["archive"](path, collect(args.late), args.record)
