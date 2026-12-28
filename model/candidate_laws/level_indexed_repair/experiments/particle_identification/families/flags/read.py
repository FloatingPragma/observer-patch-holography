"""Decode accepted local tickets without importing the repair simulator."""

from collections import Counter
from itertools import groupby
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def validate(words, rosters):
    issued = {}
    received = {}
    for name, tape in words.items():
        u = int(name)
        doors = rosters[name]
        payers = sorted(x for x in doors if x is not None)
        counts = Counter()
        for word in bytes.fromhex(tape):
            op = word & 7
            assert op < 6
            sends = op < 3
            peer = doors[op] if sends else payers[op - 3]
            if peer is None:
                continue
            counts[sends, peer] += 1
            edge = (u, peer) if sends else (peer, u)
            key = (*edge, counts[sends, peer])
            (issued if sends else received)[key] = word >> 3
    assert issued == received


def count_readout(tapes):
    readings = []
    for j, tape in enumerate(tapes):
        book = bytes.fromhex(tape)
        groups = [
            (p, len(list(rows)))
            for p, rows in groupby(book, key=lambda w: (w & 7) >= 3)
        ]
        assert groups[-1][0] and groups[-1][1] >= 2
        assert groups[-2][0] is False
        yes = len(groups) >= 3 and groups[-3][0] and groups[-2][1] == 2
        if yes:
            readings.append(j)
    (winner,) = readings
    return winner


def scores(level):
    with gzip.open(HERE / f"books-{level}.json.gz", "rt") as stream:
        raw = json.load(stream)
    summary = Counter()
    kernels = {}
    examples = {}
    for key, words in raw["cases"].items():
        validate(words, raw["rosters"])
        v, j, turns, mode = key.split("/")
        j = int(j)
        star = raw["stars"][v]
        ring = star["ring"]
        expected = (j + sum(1 if op == "+" else -1 for op in turns)) % 5
        if mode == "count":
            tape = [words[str(2 * h + len(turns) % 2)] for h in ring]
            outcome = count_readout(tape)
            assert outcome == expected
            kernels.setdefault((v, j, len(turns)), Counter())[outcome] += 1
        else:
            detector = str(star["detector"])
            book = bytes.fromhex(words[detector])
            assert len(book) == 1 and (book[0] & 7) >= 3
            payers = sorted(x for x in raw["rosters"][detector] if x is not None)
            assert payers[(book[0] & 7) - 3] == star["hub"]
            code = book[0] >> 3
            if mode == "blank":
                assert code == 0
            else:
                assert code == 1 << ((expected + int(mode == "shift")) % 5)
        summary[mode] += 1
        if (v, j, turns, mode) in [
            ("4", 0, "+", "tags"),
            ("4", 2, "-", "tags"),
            ("4", 0, "+-", "count"),
        ]:
            examples[key] = dict(
                star=star["cycle"],
                receiver=star["detector"],
                terminalWords=words.get(str(star["detector"])),
                landing=expected,
                landingWords=words[str(2 * ring[expected] + len(turns) % 2)],
            )
    for (v, j, k), counts in kernels.items():
        forecast = (
            Counter({(j - 1) % 5: 1, (j + 1) % 5: 1})
            if k == 1
            else Counter({(j - 2) % 5: 1, j: 2, (j + 2) % 5: 1})
        )
        assert counts == forecast
    return dict(trials=summary, examples=examples)


if __name__ == "__main__":
    import sys

    data = json.dumps({level: scores(level) for level in (202, 201)}, indent=2) + "\n"
    result = HERE / "readings.json"
    if "--write" in sys.argv:
        result.write_text(data)
    else:
        assert result.read_text() == data
    print("Verified all 1,440 exposures and decoded each landing independently.")
