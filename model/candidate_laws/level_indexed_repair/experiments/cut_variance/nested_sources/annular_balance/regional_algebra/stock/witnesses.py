"""Find and certify panels of local books sufficient for the original interior."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
ANNULUS = HERE.parents[1]
PANELS = {3: (3, 7, 8, 9, 18, 19, 31), 4: (0, 2, 6, 7, 20, 34), 5: (1, 3, 9, 17)}
OLD = {3: (0, 9, 18, 19, 31), 4: (0, 2, 6), 5: (0, 2, 6)}
DISJOINT = {
    3: [(3,), (9,), (18,), (19,), (31,), (8, 23), (7, 16, 33)],
    4: [(2,), (6,), (20,), (34,), (0, 3), (7, 16, 33, 52)],
    5: [(1,), (0, 3), (2, 9, 11), (6, 17, 53)],
}


def enroll(load):
    old = load(ANNULUS / "books.json.gz") | load(HERE / "books.json.gz")
    exterior = load(HERE / "exterior" / "books.json.gz")
    for seed, record in sorted(old.items()):
        yield (
            int(seed),
            {
                k: (
                    book,
                    exterior[f"{seed}/{k}"]["books"]["report"],
                    exterior[f"{seed}/{k}"]["credit4"],
                )
                for k, book in record["arms"].items()
            },
        )
    for seed, record in sorted(
        load(HERE / "parity" / "fresh" / "books.json.gz").items()
    ):
        yield (
            int(seed),
            {
                k: (v["source"], v["exterior"], v["startCredit4"])
                for k, v in record["arms"].items()
            },
        )


def tally(classes, answers, exterior):
    """The count of distinct answers actually delivered to 4 is d per class."""
    mult = {}
    hist = Counter()
    for members in classes.values():
        count = len({answers[k] for k in members})
        assert count == len(members) == len({exterior[k] for k in members})
        hist[count] += 1
        for key in members:
            mult[key] = count
    result = {}
    for mode in ("donor", "parity"):
        ratio = Fraction(1)
        for key, d in mult.items():
            m, donor = map(int, key.split("/"))
            sign_d = 1 if donor == 3 else -1
            sign_p = 1 if (m.bit_count() + int(donor == 3)) % 2 == 0 else -1
            ratio *= Fraction(d) ** -(sign_d if mode == "donor" else sign_p)
        result[mode] = str(ratio)
    widths = prod(d ** (d * n) for d, n in hist.items())
    return dict(
        classCount=len(classes),
        widthHistogram=dict(sorted(hist.items())),
        opennessExp16=widths,
        entropyExp16=str(Fraction(16**16, widths)),
        entropySlopeExp16=result,
    )


def read():
    ext = run_path(str(HERE / "exterior" / "read.py"))
    load = ext["load"]
    lab = ANNULUS.parents[1]
    geo = load(lab / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    cuts = list(
        run_path(str(lab / "shared" / "measure.py"))["rims"](sites, geo["sink"])
    )
    original = json.loads((HERE / "parity" / "readings.json").read_text())
    fresh = json.loads((HERE / "parity" / "fresh" / "readings.json").read_text())[
        "openings"
    ]
    bounds = {c: {} for c in PANELS}
    older_failures = {c: {} for c in PANELS}
    joint_singles = {c: set(cuts[c][0]) for c in PANELS}
    summary = {}
    for seed, cases in enroll(load):
        assert len(cases) == 16
        books = {
            k: {int(h): t for h, t in raw.items() if t}
            for k, (raw, _, _) in cases.items()
        }
        answers = {}
        for k, (_, report, start) in cases.items():
            word = ext["books"](report)
            ext["check_tickets"](word, sites)
            answer, marks = ext["decode"](word, sites, start)
            assert marks[1] > marks[0]
            m, donor = map(int, k.split("/"))

            def net(h):
                return sum(
                    1 if (w & 7) < 3 else -1 for w in bytes.fromhex(books[k].get(h, ""))
                )

            assert (net(0), net(9), *answer) == (
                int(donor == 0),
                int(bool(m & 1)),
                bool(m & 2),
                bool(m & 4),
            )
            answers[k] = answer
        summary[seed] = {}
        for cut, panel in PANELS.items():
            region = cuts[cut][0]
            assert 4 not in region and set(panel) <= region
            data = defaultdict(list)
            exterior = {}
            for k, book in books.items():
                exterior[k] = tuple(
                    sorted((h, raw) for h, raw in book.items() if h not in region)
                )
                data[tuple(book.get(h, "") for h in panel)].append(k)
            for first, second in combinations(sorted(cases), 2):
                changed = tuple(
                    sorted(
                        h
                        for h in region
                        if books[first].get(h, "") != books[second].get(h, "")
                    )
                )
                assert bool(changed) == bool(set(panel).intersection(changed))
                # Two distinct joint histories are resolved by the panel and 4.
                assert changed or answers[first] != answers[second]
                if changed in DISJOINT[cut]:
                    bounds[cut].setdefault(changed, (seed, first, second))
                if changed and not set(OLD[cut]).intersection(changed):
                    older_failures[cut].setdefault(seed, (first, second, changed))
                if answers[first] == answers[second]:
                    joint_singles[cut].intersection_update(changed)
            counts = tally(data, answers, exterior)
            if str(seed) in original:
                gold = original[str(seed)]["cuts"][str(cut)]["entropyExp16"]
            else:
                ref = fresh[str(seed)]["cuts"][str(cut)]
                gold = {"donor": ref["donorExp16"], "parity": ref["parityExp16"]}
            assert counts["entropySlopeExp16"] == gold
            summary[seed][cut] = counts
    assert set(summary) == {1500, 1502, 1507, 1508, *range(1510, 1526)}
    for cut, groups in DISJOINT.items():
        assert len(groups) == len(PANELS[cut]) and set(bounds[cut]) == set(groups)
        assert sum(map(len, groups)) == len(set().union(*map(set, groups)))
        assert not joint_singles[cut]
        assert all(seed >= 1510 for seed in older_failures[cut])
    assert [len(fails) for fails in older_failures.values()] == [3, 6, 6]
    return dict(
        byOpening=summary,
        lowerBound={c: [[list(g), *bounds[c][g]] for g in DISJOINT[c]] for c in PANELS},
        oldPanelFailures=older_failures,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--json", action="store_true", help="show each exact entropy and witness"
    )
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = read()
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(
            "Verified 320 preparations, 7,200 pair comparisons, and 60 counted entropies."
        )
        for depth in PANELS:
            print(
                "Depth",
                depth,
                "minimum",
                len(PANELS[depth]),
                "disjoint supports",
                result["lowerBound"][depth],
            )
            print("Original panel misses on", sorted(result["oldPanelFailures"][depth]))
