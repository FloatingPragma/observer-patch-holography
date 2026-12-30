"""Late, independently purchased work probes on the ordinary resting captures."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parent / "acquire.py"))
P = APP["P"]
PROBES = (32676891, 32674325)
MENU = ("", "A", "B", "AB")


def acquire(width, reverse, resident):
    base, ids = APP["opening"](
        width, reverse, "resident" if resident else "normal", True
    )
    # Enrol two initially vacant neighbours of each probe emitter for the off settings.
    gates = []
    for probe, catcher in zip(PROBES, (APP["A"], APP["B"]), strict=True):
        parks = [u for u in P.chart(probe) if u != catcher]
        assert len(parks) == 2 and not any(base.stock[ids[u]] for u in parks)
        gates.append((probe, *parks))
    stations = set(APP["MAIN"]).union(*gates)
    assert len(set(gates[0]) | set(gates[1])) == 6
    roster = {}

    def enrol(u):
        i = ids[u]
        roster[u] = (
            P.chart(u),
            [
                2 * base.a.names[j // 2] + int(j) % 2
                for j in base.a.priority[i]
                if j >= 0
            ],
        )

    for u in stations:
        enrol(u)

    def pay(bank, budget):
        local = [ids[u] for u in budget]
        end = P.reserve(bank, local)
        P.advance_reserved(end, local)
        assert end.settled and not end.remaining and not end.stock[end.a.sink]
        prefix = bank.credit + bank.debit
        words = {}
        for j in np.flatnonzero(end.credit + end.debit != prefix):
            i = int(j)
            u = 2 * end.a.names[i // 2] + i % 2
            enrol(u)
            words[u] = end.words(i)[prefix[i] :].tobytes().hex()
        return end, words

    rows = {}
    for key in MENU:
        rest, arrivals = pay(base, [APP["ARRIVAL"][c] for c in key])
        settings = {}
        for a in range(3):
            for b in range(3):
                load, gates_opened = pay(rest, [gates[0][a], gates[1][b]])
                tests = []
                for offer in range(3):
                    bid, work = pay(load, [APP["M"]] * offer)
                    _, close = pay(bid, [APP["K"]])
                    tests.append([work, close])
                settings[f"{a}{b}"] = dict(probe=gates_opened, tests=tests)
        rows[key] = dict(arrivals=arrivals, settings=settings)
    opening = {u: [int(base.stock[ids[u]]), int(base.hand[ids[u]])] for u in roster}
    return dict(roster=roster, opening=opening, gates=gates, rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    runs = [
        [acquire(3, order, resident) for resident in (False, True)]
        for order in (False, True)
    ]
    assert runs == [
        [acquire(5, order, resident) for resident in (False, True)]
        for order in (False, True)
    ]
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Both collars agree for all 864 completed native bid trials.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
