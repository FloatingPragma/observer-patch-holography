"""On disposable copies after the free arrival, equalize the known funding difference."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "acquire.py"))
OLD = S["COMMON"]["LAB"]
TURNS = S["TURNS"]


def capture(width):
    previous = S["M"]["load"](HERE.parent / "books.json.gz")[str(width)]
    prices = {}

    def mount(arm, h, stations, motors, opening, loc, register, words, clock, bids):
        if arm != "C3" or h == 12:
            return None
        taps = [register(m)["doors"] for m in motors]

        def trial(cut, turns, funding):
            from continuation import reserve, advance_reserved

            fork = reserve(cut, funding)
            advance_reserved(fork, funding, limit=0)
            current = [turns[m] for m in motors]
            retired = []
            while min(current) < TURNS:
                assert not fork.settled
                before = [int(fork.debit[loc(m)]) for m in motors]
                fork.advance(limit=1)
                for j, (m, peers) in enumerate(zip(motors, taps, strict=True)):
                    diff = int(fork.debit[loc(m)]) - before[j]
                    if diff and current[j] < TURNS:
                        assert diff == 3
                        current[j] += 1
                        for v in peers:
                            idx = loc(v)
                            retired.append([m, v, *clock(fork, v)])
                            assert fork.stock[idx] > 0
                            fork.stock[idx] -= 1
                            fork.stock[fork.a.sink] += 1
            fork.advance()
            assert fork.settled and fork.remaining == cut.remaining
            return {"retired": retired, "book": words(cut, fork)}

        def receipt(s, cut, turns):
            j = stations.index(s)
            payer = stations[j - 1]
            label = ("XY", "YZ")[j - 1]
            frame = {
                "prefix": words(opening, cut),
                "bids": bids(cut),
                "motor_turns": [turns[m] for m in motors],
            }
            old = previous["experiments"]["flight"][label]
            assert all(frame[key] == old[key] for key in frame)
            watched = sorted(
                set((payer, s)).union(*(register(v)["doors"] for v in (payer, s)))
            )
            sites = set(watched)
            samples = {}
            for programme, home, amount in (
                ("zero", payer, 0),
                ("four", payer, 4),
                ("five", payer, 5),
                ("six", payer, 6),
                ("other", s, 5),
            ):
                purchases = {}
                for buyer in (None, payer, s):
                    funding = Counter({loc(home): amount})
                    if buyer is not None:
                        funding[loc(buyer)] += 96
                    branch = trial(cut, turns, funding)
                    sites.update(map(int, branch["book"]))
                    purchases["zero" if buyer is None else str(buyer)] = branch
                samples[programme] = purchases
            assert samples["zero"] == old["arms"]
            frame.update(
                watched=watched,
                local={str(v): [int(cut.hand[loc(v)]), *clock(cut, v)] for v in sites},
                samples=samples,
            )
            prices[label] = frame

        return receipt

    cuts = {}
    mounted = OLD["series"](width, cuts, flight_instrument=mount)
    baseline = S["M"]["load"](S["LEGS"] / "books.json.gz")[str(width)]
    assert S["M"]["load"](S["LEGS"] / "cuts.json.gz")[str(width)] == cuts
    for k in ("sources", "trials", "pairs"):
        assert json.loads(json.dumps(mounted[k])) == baseline[k]
    return {"roster": mounted["roster"], "prices": prices}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    out = {str(w): capture(w) for w in (14, 18)}
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(
        "All after-arrival funding controls and the unchanged timed flights reproduced."
    )
