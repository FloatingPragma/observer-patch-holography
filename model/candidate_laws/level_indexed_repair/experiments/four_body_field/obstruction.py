"""Verify six actual receipts exclude an exact common 1+1 Minkowski order."""

import gzip
import json
from itertools import pairwise
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "observer_trials"))
from geometry import decode, reachable, station_tracks


def check(trial, proof):
    assert trial["seed"] == proof["seed"] and trial["plan"] == proof["plan"]
    books = trial["books"]
    before, after = decode(books, trial["sink"])
    tracks = station_tracks(books, set(before))
    witness = proof["certificate"]
    receipts = []
    for site, credit, entry, payer, side, ordinal in witness["receipts"]:
        book = books[str(site)]
        offset = entry - book["credit"] - book["debit"] - 1
        track = tracks[site]
        event = (payer, side, ordinal, 1)
        assert 0 <= offset < len(track) and track[offset] == event
        assert credit == book["credit"] + sum(e[-1] for e in track[:offset + 1])
        receipts.append(event)
    assert len(set(receipts)) == len(receipts)
    successors = [reachable(after, e) for e in receipts]
    relations = {(i, j) for i, reach in enumerate(successors)
                 for j, e in enumerate(receipts) if i != j and e in reach}
    assert relations == set(map(tuple, witness["precedes"]))
    directions = list(map(tuple, witness["forcedDirections"]))
    assert directions[0] == tuple(reversed(directions[-1]))
    for a, b in directions:
        assert a != b and (a, b) not in relations and (b, a) not in relations
    for p, q in pairwise(directions):
        # One incomparable pair endpoint stays fixed, the other two lie
        # in causal order. In 1+1 both pairs have the same spatial direction.
        changes = [(a, b) for a, b in zip(p, q) if a != b]
        assert len(changes) == 1
        a, b = changes[0]
        assert (a, b) in relations or (b, a) in relations
    assert len({i for pair in directions for i in pair}) == len(receipts)


if __name__ == "__main__":
    trials = json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes()))
    proofs = json.loads((HERE / "obstructions.json").read_text())
    assert len(trials) == len(proofs) == 4
    for trial, proof in zip(trials, proofs):
        check(trial, proof)
        print(trial["seed"], trial["plan"], "six receipts exclude a common 1+1 chart")
