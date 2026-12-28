"""Acquire joint gate exposures and every local suffix on their original clock."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402


def acquire(bank, first, second, gate):
    """Same two locally armed gates as the original concurrent experiment."""
    source = [8]
    for home, centre in [(0, first), (2, second)]:
        source.extend([home] * 3 if centre else bank.a.near[home].tolist())
    run = reserve(bank, source + [9, 48])
    grants = source
    armed_9 = False
    releases = {}
    while grants or not run.settled:
        old_credit = {h: int(run.credit[h]) for h in (9, 48)}
        old_debit = int(run.debit[9])
        advance_reserved(run, grants, limit=1)
        armed_9 = armed_9 or run.debit[9] > old_debit
        grants = []
        for home in (9, 48):
            if home in releases or (home == 9 and not armed_9):
                continue
            for credit in range(old_credit[home] + 1, int(run.credit[home]) + 1):
                if home == 48 or gate == "first" or credit % 2 == int(gate == "odd"):
                    releases[home] = [credit, int(run.credit[home])]
                    grants.append(home)
                    break
    assert set(releases) == {9, 48} and run.stock[-1] == bank.stock[-1] + 9
    days = bank.credit + bank.debit
    words = {}
    for home in np.flatnonzero(run.credit + run.debit != days):
        words[str(home)] = run.words(home)[days[home] :].tobytes().hex()
    return {
        "words": words,
        "releases": releases,
        "marks18": run.known[18].tolist(),
        "marks48": run.known[48].tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    graph = prepare(202, seed=1499, placement=1, stock=4, reverse_priority=True)
    bank = Settlement(graph).advance()
    homes = np.flatnonzero(graph.active).tolist()
    result = {
        "opening": bank.fingerprint(),
        "sink": graph.sink,
        "stations": {
            str(h): [
                graph.near[h].tolist(),
                graph.priority[h].tolist(),
                int(bank.credit[h]),
                int(bank.debit[h]),
                bank.sent[h].tolist(),
            ]
            for h in homes
        },
        "branches": {
            f"{i}{j}": acquire(bank, i, j, "even") for i in (0, 1) for j in (0, 1)
        },
        "controls": {
            gate: {f"{i}{j}": acquire(bank, i, j, gate) for i in (0, 1) for j in (0, 1)}
            for gate in ("odd", "first")
        },
    }
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(dest.read_bytes()) == raw
    print(
        len(homes),
        "enrolled homes; four source settings on each of three bounded Level 202 gate menus",
    )


if __name__ == "__main__":
    main()
