"""Two separated admissions in one continuing ring, read on an exterior motor."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
BENCH, S, SERVICE = LAB["BENCH"], LAB["S"], LAB["SERVICE"]
FINISH = 32


def acquire(level, width=4):
    with gzip.open(HERE.parent / f"level{level}.json.gz") as f:
        previous = json.load(f)
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {j: j for j in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    names = previous["names"]
    loc = [ids[u] for u in names]
    local = {u: i for i, u in enumerate(loc)}
    chart = [
        [
            [local.get(int(j)) for j in mesh.near[u]],
            [local.get(int(j)) for j in mesh.priority[u] if j >= 0],
        ]
        for u in loc
    ]
    assert chart == previous["chart"]
    ring, source, catcher, motor = loc[:6], loc[0], loc[6], loc[12]
    assert set(mesh.near[motor]).isdisjoint(ring)
    stock = np.zeros_like(mesh.stock)
    stock[loc[:13]] = 1
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    offsets = [chart[i][0].index((i - 1) % 6) for i in range(6)]
    openings = [h for h in LAB["product"](range(3), repeat=6) if LAB["rooted"](h)]
    assert len(openings) == 320
    programs = ((True, 15), (True, 16), (True, 17), (False, 15))
    cases = {f"{int(first)}/{gate}": [] for first, gate in programs}
    library = {}
    blank = None

    def run(cold, first, gate, second=True):
        total = int(first) + int(second)
        grants = {motor: 3 * FINISH}
        if total:
            grants[source] = total
        bank = S.reserve(cold, grants)
        S.advance_reserved(bank, {motor: 3 * FINISH}, limit=0)
        for tick in range(1, FINISH + 1):
            assert SERVICE["mounted"](bank, [motor] * 3) == 0
            active = [j for j in ring if bank.stock[j] > 1]
            if active:
                (worker,) = active
                assert SERVICE["mounted"](bank, [worker]) == 0
            if tick in (1, gate):
                assert all(bank.stock[j] == 1 for j in ring)
                if (first and tick == 1) or (second and tick == gate):
                    S.advance_reserved(bank, {source: 1}, limit=0)
        assert not bank.remaining and all(bank.stock[j] == 1 for j in ring)
        assert sum(int(bank.credit[j]) for j in loc[6:12]) == FINISH + total
        assert bank.debit[catcher] == 0
        words = tuple(bank.words(j).tobytes().hex() for j in loc)
        assert sum(map(len, words)) == 2 * int((bank.credit + bank.debit).sum())
        return library.setdefault(words, len(library))

    for k, h in enumerate(openings):
        hand = np.zeros_like(mesh.hand)
        hand[ring] = [(a + b) % 3 for a, b in zip(h, offsets, strict=True)]
        hand[motor] = chart[12][0].index(6)
        cold = S.Settlement(replace(mesh, hand=hand)).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        if k == 0:
            blank = run(cold, False, 15, False)
        for first, gate in programs:
            cases[f"{int(first)}/{gate}"].append(run(cold, first, gate))
    return dict(
        names=names,
        chart=chart,
        ticks=FINISH,
        books=list(library),
        runs=cases,
        blank=blank,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for level in (1, 202):
        data = acquire(level)
        if level == 202:
            assert data == acquire(level, 6)
        payload = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(payload, mtime=0))
        assert payload == gzip.decompress(path.read_bytes())
        print(f"Level {level}: all continuing books reproduced", flush=True)
