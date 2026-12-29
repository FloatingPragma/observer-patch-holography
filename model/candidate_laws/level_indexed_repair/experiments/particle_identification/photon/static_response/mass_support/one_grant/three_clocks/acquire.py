"""Time three ring outlets on their own separately funded motors."""

from dataclasses import replace
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SINGLE = run_path(str(HERE.parent / "acquire.py"))
BENCH, S, SERVICE = SINGLE["BENCH"], SINGLE["S"], SINGLE["SERVICE"]
STATIONS = (0, 2, 4)
PROTOCOLS = {"equal": (1, 1, 1), "unequal": (3, 1, 2)}
SPAN = 15


def apparatus(level, width, stations):
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    inverse = {v: k for k, v in ids.items()}
    filename = "small.json.gz" if level == 1 else "books.json.gz"
    with gzip.open(BENCH["STATIC"] / filename) as f:
        survey = json.load(f)
    names = survey["sites"][:12]
    rim = [ids[names[6 + i]] for i in stations]
    ring = [ids[u] for u in names[:6]]
    candidates = [
        sorted(inverse[int(j)] for j in mesh.near[c] if inverse[int(j)] not in names)
        for c in rim
    ]
    for motor_names in product(*candidates):
        motors = [ids[u] for u in motor_names]
        if len(set(motors)) == len(rim) and all(
            set(mesh.near[m]).intersection(ring + rim + motors) == {c}
            for m, c in zip(motors, rim, strict=True)
        ):
            break
    else:
        raise ValueError("The requested receivers have no independent motor placement.")
    names.extend(motor_names)
    for m, c in zip(motors, rim, strict=True):
        assert set(mesh.near[m]).intersection(ring + rim + motors) == {c}
        for j in mesh.near[m]:
            u = inverse[int(j)]
            if u not in names:
                names.append(u)
    loc = [ids[u] for u in names]
    idx = {u: i for i, u in enumerate(loc)}
    chart = [
        [
            [idx.get(int(j)) for j in mesh.near[u]],
            [idx.get(int(j)) for j in mesh.priority[u] if j >= 0],
        ]
        for u in loc
    ]
    offsets = [chart[i][0].index((i - 1) % 6) for i in range(6)]
    for i, k in enumerate(offsets):
        assert [chart[i][0][(k + j) % 3] for j in range(3)] == [
            (i - 1) % 6,
            (i + 1) % 6,
            i + 6,
        ]
    stock = np.zeros_like(mesh.stock)
    stock[ring + rim + motors] = 1
    hands = np.zeros_like(mesh.hand)
    for m, c in zip(motors, rim, strict=True):
        hands[m] = list(mesh.near[m]).index(c)
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    return mesh, names, loc, chart, offsets, hands, ring, rim, motors


def acquire(level, width=4):
    mesh, names, loc, chart, offsets, hands, ring, rim, motors = apparatus(
        level, width, STATIONS
    )
    openings = SINGLE["product"](range(3), repeat=6)
    openings = [h for h in openings if SINGLE["rooted"](h)]
    assert len(openings) == 320
    cases = {p: [] for p in PROTOCOLS}
    blank = {}
    library = {}

    def trial(cold, source, protocol):
        rates = PROTOCOLS[protocol]
        order = list(range(3)) if protocol == "equal" else [2, 1, 0]
        funding = {m: 3 * (1 + SPAN * r) for m, r in zip(motors, rates, strict=True)}
        budget = funding if source is None else {**funding, ring[source]: 1}
        b = S.reserve(cold, budget)
        S.advance_reserved(b, funding, limit=0)
        assert SERVICE["mounted"](b, [motors[i] for i in order for _ in range(3)]) == 0
        assert all(b.credit[c] == 1 for c in rim)
        assert not (b.debit[ring] + b.credit[ring]).any()
        if source is not None:
            S.advance_reserved(b, {ring[source]: 1}, limit=0)
        beat = [motors[i] for i in order for _ in range(3 * rates[i])]
        for step in range(SPAN):
            active = [u for u in ring if b.stock[u] > 1]
            if not active:
                break
            assert len(active) == 1 and SERVICE["mounted"](b, beat + active) == 0
        assert all(b.stock[u] == 1 for u in ring)
        rest = [
            motors[i]
            for i in order
            for _ in range(funding[motors[i]] - int(b.debit[motors[i]]))
        ]
        if rest:
            assert SERVICE["mounted"](b, rest) == 0
        assert not b.remaining and all(b.stock[m] == 1 for m in motors)
        pages = tuple(b.words(u).tobytes().hex() for u in loc)
        assert sum(map(len, pages)) == 2 * int((b.debit + b.credit).sum())
        return library.setdefault(pages, len(library))

    for j, h in enumerate(openings):
        hands[ring] = [(a + b) % 3 for a, b in zip(h, offsets, strict=True)]
        cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        for p in PROTOCOLS:
            if j == 0:
                blank[p] = trial(cold, None, p)
            for source in STATIONS:
                cases[p].append(trial(cold, source, p))
    return dict(
        names=names,
        chart=chart,
        span=SPAN,
        protocols=PROTOCOLS,
        runs=cases,
        blank=blank,
        books=list(library),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    for level in (1, 202):
        data = acquire(level)
        if level == 202:
            assert data == acquire(level, 6)
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        dest = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print("Three funded clocks verified at level", level, flush=True)
