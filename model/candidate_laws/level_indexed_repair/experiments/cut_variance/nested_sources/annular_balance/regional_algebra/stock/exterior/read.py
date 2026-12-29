"""Count the exterior answers delivered to 4 at fixed complete interior records."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANN = HERE.parents[2]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def books(raw):
    return {int(h): bytes.fromhex(word) for h, word in raw.items()}


def events(tape, h, sites):
    ports = sites[h]["near"] + sites[h]["priority"]
    return [("out" if (w & 7) < 3 else "in", ports[w & 7], w >> 3) for w in tape]


def check_tickets(fresh, sites):
    sides = defaultdict(list)
    for h, tape in fresh.items():
        for direction, peer, payload in events(tape, h, sites):
            sides[h, peer].append((direction, payload))
    for (h, peer), tape in sides.items():
        assert sides.get((peer, h)) == [("out" if d == "in" else "in", w) for d, w in tape]


def decode(fresh, sites, credit):
    tape = events(fresh[4], 4, sites)
    first, last = (i for i, (d, h, _) in enumerate(tape) if (d, h) == ("in", 13))
    answer = [(d, h) for d, h, _ in tape[first + 1:last]]
    bits = (("out", 13) in answer, ("in", 1) in answer)
    expected = ([("in", 1)] if bits[1] else []) + ([("out", 13)] if bits[0] else [])
    assert answer == expected
    marks = [credit + sum(d == "in" for d, _, _ in tape[:i + 1]) for i in (first, last)]
    return bits, marks


def read():
    geo = load(ANN.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    measure = run_path(str(ANN.parents[1] / "shared/measure.py"))
    cuts = list(measure["rims"](sites, geo["sink"]))
    archive = load(HERE / "books.json.gz")
    banks = load(ANN / "books.json.gz") | load(HERE.parent / "books.json.gz")
    counted = json.loads((HERE.parent / "counted.json").read_text())
    output = {}
    marks = {}
    for seed, bank in sorted(banks.items()):
        for k in (3, 4, 5):
            homes = sorted(cuts[k][0])
            assert 4 not in homes and 0 in homes and 3 in homes and 9 in homes
            rows = {}
            for mode in ("report", "off", "on", "leak"):
                # Each class is an originally identical inside. Within each, group by
                # the added inside record, then read the available reports at home 4.
                groups = defaultdict(lambda: defaultdict(list))
                by_donor = defaultdict(dict)
                for key, raw in bank["arms"].items():
                    mask, donor = map(int, key.split("/"))
                    arm = archive[f"{seed}/{key}"]
                    original = books(raw)
                    fresh = books(arm["books"][mode])
                    check_tickets(fresh, sites)
                    answer, times = decode(fresh, sites, arm["credit4"])
                    expected = (bool(mask & 2), bool(mask & 4))
                    if mode in ("report", "leak"):
                        assert answer == expected
                    else:
                        assert answer == (mode == "on", mode == "on")
                    old = tuple(original.get(h, b"") for h in homes)
                    new = tuple(fresh.get(h, b"") for h in homes)
                    groups[old][new].append(answer)
                    by_donor[donor][old] = True
                    if mode == "report" and k == 3:
                        marks[f"{seed}/{key}"] = times
                assert set(by_donor[0]).isdisjoint(by_donor[3])
                if mode in ("report", "off", "on"):
                    assert all(len(g) == 1 for g in groups.values())
                sizes = []
                for donor in (0, 3):
                    counts = []
                    for old in by_donor[donor]:
                        for answers in groups[old].values():
                            width = len(set(answers))
                            if mode in ("report", "leak"):
                                assert width == len(answers)
                            else:
                                assert width == 1
                            counts.append(width)
                    sizes.append(sorted(counts))
                rows[mode] = sizes
                if mode == "report":
                    assert sizes == counted[seed][str(k)]["donorCompletionSizes"]
                    # Uniform within each donor arm: E3 log(width) − E0 log(width).
                    sums = [prod(w**w for w in arm) for arm in sizes]
                    slope = Fraction(sums[1], sums[0])
                    assert str(slope) == counted[seed][str(k)]["opennessSlopeExp8"]
            output[f"{seed}/{k}"] = rows
    assert len(archive) == len(marks) == 64
    assert output["1502/3"]["report"] == [[4, 4], [2, 2, 2, 2]]
    assert output["1502/3"]["leak"] == [[2] * 4, [2] * 4]
    return dict(exteriorWidths=output, markerCreditsAt4=marks)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = read()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_text())
    print("Verified the 256 reporting windows, bilateral tickets and three interior cuts.")
