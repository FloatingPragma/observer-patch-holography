"""Independently score the prices of the three named tasks from bilateral tickets."""

import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "read.py"))
decode, meter, assay, signed, G, L, R = (
    parent[k] for k in ("decode", "meter", "assay", "signed", "G", "L", "R")
)


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def bilateral(frame, roster, payer, recipient):
    words, transfer = decode(frame, roster)
    assert transfer == {(payer, recipient, 0): 1}
    assert words == {payer: [("out", recipient, 0)], recipient: [("in", payer, 0)]}


def costs(trials, roster, j, ready, free):
    doors = roster[str(j)][0]
    costs = []
    for target, attempts in zip(doors, trials, strict=True):
        distance = (doors.index(target) - ready) % 3
        expected = []
        for step in range(distance + 1):
            if step or not free:
                expected.append(8)
            expected.append(0)
        assert [status for status, _ in attempts] == expected
        issue = 0
        for status, books in attempts:
            if status == 8:
                assert books == {}
            else:
                bilateral(books, roster, j, doors[(ready + issue) % 3])
                issue += 1
        costs.append(expected.count(8))
    return costs


def main():
    data = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    calibrated = load(parent["ORIGINAL"] / "books.json.gz")
    assert set(data) == {f"{p}/{j}" for p, j in product(range(2), (L, R))}
    science = 0
    for p, j in product(range(2), (L, R)):
        roster = prior["rosters"][p]
        q, offsets = meter(roster, calibrated["support"], calibrated["reporters"])
        assert len(offsets) == 85 and not q.get(G)
        rows = data[f"{p}/{j}"]
        assert set(rows) == {"plus", "zero", "direct", "blank"}
        reference = assay(rows["blank"]["assay"], roster, offsets)
        doors = roster[str(j)][0]
        initial = doors.index(G)
        for name, row in rows.items():
            previous = prior["cases"][f"{p}/{j}/{j}/0"][name]
            occupied = name != "blank"
            real = name in ("plus", "zero")
            assert (
                row["flight"] == previous["flight"] and len(row["flight"]) == 17 * real
            )
            assert all(str(j) not in frame for frame in row["flight"])
            assert row["assay"] == previous["assay"]
            readings = assay(row["assay"], roster, offsets)
            assert signed(sum(readings.values()) - sum(reference.values())) == int(
                name == "plus"
            )
            probe = row["probe"]
            assert (
                len(probe) == 1 + 2 * occupied
                and probe[: 1 + occupied] == previous["interaction"]
            )
            bilateral(probe[0], roster, j, G)
            if occupied:
                bilateral(probe[1], roster, G, j)
                bilateral(probe[2], roster, j, doors[(initial + 1) % 3])
            stages = {
                "pregrant": (0, False),
                "funded": (0, True),
                "issued": (1, False),
                "returned": (1, occupied),
                "after": (1 + int(occupied), False),
            }
            assert set(row["panels"]) == set(stages)
            prices = {}
            for cut, (advance, free) in stages.items():
                prices[cut] = costs(
                    row["panels"][cut], roster, j, (initial + advance) % 3, free
                )
                assert sorted(prices[cut]) == ([0, 1, 2] if free else [1, 2, 3])
            if occupied:
                assert prices["funded"] != prices["returned"]
                assert prices["funded"].index(0) == initial
                assert prices["returned"].index(0) == (initial + 1) % 3
            if real:
                science += 1
                assert row["panels"] == rows["direct"]["panels"]
    assert science == 8
    print(
        "8 reciprocal flights: the three task prices at J sort to 0,1,2 both before issue and on return."
    )
    print(
        "The free named door advances once. The empty target gives no return and prices 1,2,3."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
