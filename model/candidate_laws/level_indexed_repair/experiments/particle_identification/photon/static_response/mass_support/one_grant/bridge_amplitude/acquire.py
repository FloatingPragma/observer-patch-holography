"""Record the two absorber clocks on a ring interrupted by one empty station."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "three_clocks/acquire.py"))
S, SERVICE = BASE["S"], BASE["SERVICE"]
SPAN = 12


def acquire(level, width):
    mesh, names, loc, chart, offsets, hands, ring, rim, motors = BASE["apparatus"](
        level, width, (2, 3)
    )
    stock = mesh.stock.copy()
    stock[ring[5]] = 0
    mesh = replace(mesh, stock=stock)
    words = {}
    groups = {}
    for name, rates in (("equal", (1, 1)), ("unequal", (2, 3))):
        runs, direct = [], []

        def shoot(cold, source):
            order = (0, 1) if name == "equal" else (1, 0)
            funding = {
                m: 3 * (1 + SPAN * r) for m, r in zip(motors, rates, strict=True)
            }
            budget = dict(funding)
            if source is not None:
                budget[ring[source]] = 1
            b = S.reserve(cold, budget)
            S.advance_reserved(b, funding, limit=0)
            pay = SERVICE["mounted"]
            assert pay(b, [motors[j] for j in order for _ in range(3)]) == 0
            assert all(b.credit[u] == 1 for u in rim)
            assert not (b.credit[ring] + b.debit[ring]).any()
            if source is not None:
                S.advance_reserved(b, {ring[source]: 1}, limit=0)
            beat = [motors[j] for j in order for _ in range(3 * rates[j])]
            moves = 0
            while moving := [u for u in ring[:5] if b.stock[u] > 1]:
                assert len(moving) == 1 and moves < SPAN
                assert pay(b, beat + moving) == 0
                moves += 1
            assert all(b.stock[u] == 1 for u in ring[:5])
            assert b.debit[ring[5]] == 0 and b.stock[ring[5]] == b.credit[ring[5]] <= 1
            if moves < SPAN:
                assert pay(b, beat * (SPAN - moves)) == 0
            assert not b.remaining and all(b.stock[u] == 1 for u in motors)
            tapes = [b.words(u).tobytes() for u in loc]
            assert sum(map(len, tapes)) == int((b.debit + b.credit).sum())
            return [words.setdefault(t, len(words)) for t in tapes]

        for opening in product(range(3), repeat=6):
            hands[ring] = [(a + b) % 3 for a, b in zip(opening, offsets, strict=True)]
            cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
            assert cold.settled and not (cold.credit + cold.debit).any()
            if not runs:
                blank = shoot(cold, None)
            if opening[2:4] == (2, 2) and not direct:
                direct = [shoot(cold, s) for s in (2, 3)]
            runs.append([shoot(cold, s) for s in (0, 1)])
        groups[name] = dict(rates=rates, blank=blank, direct=direct, runs=runs)
    return dict(
        names=names,
        chart=chart,
        span=SPAN,
        groups=groups,
        words=[w.hex() for w in words],
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 202):
        result = acquire(level, 4)
        if level == 202:
            assert result == acquire(level, 6)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
        print("Reproduced both physical clock settings on Level", level, flush=True)
