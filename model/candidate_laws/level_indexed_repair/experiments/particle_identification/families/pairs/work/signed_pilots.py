"""Test equal-and-opposite deposit deflections with either single pilot held out."""

from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read import concatenate, tickets, unpack


def acquire():
    from inventory import ANCHOR, LAYOUT, fly, interrogate, setup

    for width in (13, 15):
        trials = {}
        rosters = [{}, {}]
        for priority, short, mask, dose in product(
            range(2), range(2), range(4), range(3)
        ):
            mesh, loc, _, _, query = setup(width, priority)
            grants = [ANCHOR] * dose + [
                path[2 if short else 0]
                for bit, path in enumerate(LAYOUT[-2:])
                if mask & (1 << bit)
            ]
            bank, flight = fly(mesh, loc, grants, rosters[priority])
            key = f"{priority}/{short}/{mask}/{dose}"
            trials[key] = dict(
                grants=grants,
                flight=flight,
                query=interrogate(bank, loc, query, rosters[priority]),
            )
        current = dict(rosters=rosters, trials=trials, query=query)
        if width == 13:
            first = current
        else:
            assert first == current
    return first


def read():
    data, _ = unpack(HERE / "signed-books.json.gz")
    old, _ = unpack(HERE / "books.json.gz")
    query = data["query"]
    parked = set(old["parked"])
    assert len(query) == 130 and query == old["query"]
    responses = {}
    counts = Counter()
    for priority, short, mask in product(range(2), range(2), range(4)):
        roster = data["rosters"][priority]
        occupied = []
        for dose in range(3):
            key = f"{priority}/{short}/{mask}/{dose}"
            trial = data["trials"][key]
            assert sum(u == 0 for u in trial["grants"]) == dose
            assert len(trial["grants"]) == dose + mask.bit_count()
            if mask in (0, 3):
                previous = (
                    f"{priority}/{short}/{int(mask == 3)}/"
                    + ("pilots", "anchor", "0")[dose]
                )
                assert trial == old["trials"][previous]
                counts["repeated parent exposures"] += 1
            sent, received, loss = tickets(concatenate(trial["flight"]), roster)
            qs, qr, qloss = tickets(trial["query"], roster)
            assert loss == qloss == 0
            funds = Counter(trial["grants"])
            recovered = {u: qs[u] - qr[u] for u in query}
            for u in set(sent) | set(received) | set(funds) | set(query) | parked:
                assert int(u in parked) + funds[u] + received[u] - sent[u] == int(
                    u in parked
                ) + recovered.get(u, 0)
            assert set(recovered.values()) <= {0, 1}
            captured = {i for i, u in enumerate(query) if recovered[u] == 1}
            assert len(captured) == len(trial["grants"])
            occupied.append(captured)
            counts["flight payments"] += sum(sent.values())
            counts["query payments"] += sum(qs.values())
        assert occupied[0] < occupied[1] < occupied[2]
        (missing,) = occupied[1] - occupied[0]
        (extra,) = occupied[2] - occupied[1]
        responses[priority, short, mask] = (missing, extra)
    forecast = [(3, 76), (47, 76), (47, 76), (18, 76)]
    observed = [(3, 76), (47, 76), (18, 76), (18, 76)]
    for priority, short in product(range(2), repeat=2):
        result = [responses[priority, short, m] for m in range(4)]
        assert result == observed
        assert [i for i in range(4) if result[i] != forecast[i]] == [2]
        for mask, return_count in ((1, 0), (2, 1)):
            one = data["trials"][f"{priority}/{short}/{mask}/1"]
            books = concatenate(one["flight"])
            words = bytes.fromhex(books["7"])
            incoming = data["rosters"][priority]["7"]["incoming"]
            payers = [incoming[b - 3] for b in words if b >= 3]
            last = payers.index(0)
            assert payers[last + 1 :].count(2) == return_count
            assert [
                data["rosters"][priority]["7"]["doors"][b] for b in words if b < 3
            ] == ([2] if mask == 1 else [2, 4])
    print("Missing and added deposit indices for masks 0, 1, 2, 3:", observed)
    print("The second single-pilot arm contradicts the pilot-count forecast.")
    print(dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--acquire", action="store_true")
    group.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if args.acquire or args.record:
        raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / "signed-books.json.gz"
        if args.record:
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    read()
