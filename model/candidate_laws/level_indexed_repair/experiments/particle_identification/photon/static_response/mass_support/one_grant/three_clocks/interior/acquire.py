"""Clock three adjacent outputs during eight successive remote releases."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TRIPLE = run_path(str(HERE.parent / "acquire.py"))
S, SERVICE = TRIPLE["S"], TRIPLE["SERVICE"]
OUTLETS = (5, 0, 1)
SOURCES = (2, 3, 2, 4, 3, 3, 3, 3)
PERIOD = 16


def acquire(level, width):
    mesh, names, loc, chart, offsets, hands, ring, rim, motors = TRIPLE["apparatus"](
        level, width, OUTLETS
    )
    single = TRIPLE["SINGLE"]
    openings = [h for h in single["product"](range(3), repeat=6) if single["rooted"](h)]
    pages = {}

    def expose(cold, sources, delay, rates, reverse):
        count = 1 + PERIOD * len(sources)
        funding = {
            m: 3 * (1 + (count - 1) * r) for m, r in zip(motors, rates, strict=True)
        }
        budget = Counter(funding)
        budget.update(ring[s] for s in sources if s is not None)
        b = S.reserve(cold, budget)
        S.advance_reserved(b, funding, limit=0)
        order = (2, 1, 0) if reverse else (0, 1, 2)
        ready = [motors[k] for k in order for _ in range(3)]
        beat = [motors[k] for k in order for _ in range(3 * rates[k])]
        pay = SERVICE["mounted"]
        assert pay(b, ready) == 0
        assert all(b.credit[c] == 1 for c in rim)
        for src in sources:
            lag = int(src == 3 and delay)
            if lag:
                assert pay(b, beat) == 0
            moves = 0
            if src is not None:
                S.advance_reserved(b, {ring[src]: 1}, limit=0)
                while active := [u for u in ring if b.stock[u] > 1]:
                    assert len(active) == 1 and moves < PERIOD - lag
                    assert pay(b, beat + active) == 0
                    moves += 1
            remaining = PERIOD - moves - lag
            if remaining:
                assert pay(b, beat * remaining) == 0
        assert not b.remaining and all(b.stock[u] == 1 for u in ring + motors)
        raw = [b.words(u).tobytes() for u in loc]
        assert sum(map(len, raw)) == int((b.credit + b.debit).sum())
        return [pages.setdefault(word, len(pages)) for word in raw]

    runs = {}
    for name, rates in TRIPLE["PROTOCOLS"].items():
        rev = name == "unequal"
        group = {"normal": [], "shifted": [], "direct": [], "blank": None}
        for j, opening in enumerate(openings):
            hands[ring] = [(a + b) % 3 for a, b in zip(opening, offsets, strict=True)]
            cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
            assert cold.settled and not (cold.credit + cold.debit).any()
            if j == 0:
                group["blank"] = expose(cold, (None,) * len(SOURCES), False, rates, rev)
            for shift, tag in ((False, "normal"), (True, "shifted")):
                group[tag].append(expose(cold, SOURCES, shift, rates, rev))
            # All three opening doors point directly to their adjacent receivers.
            if all(opening[k] == 2 for k in OUTLETS) and not group["direct"]:
                group["direct"] = [
                    expose(cold, (k,), False, rates, rev) for k in OUTLETS
                ]
        assert len(group["direct"]) == 3
        runs[name] = group
    return dict(names=names, chart=chart, runs=runs, pages=[v.hex() for v in pages])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for level in (1, 202):
        records = acquire(level, 4)
        if level == 202:
            assert records == acquire(level, 6)
        raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
        dest = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as file:
                file.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print("Verified adjacent clocks on Level", level, flush=True)
