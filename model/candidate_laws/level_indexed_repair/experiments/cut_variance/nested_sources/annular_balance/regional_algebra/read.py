"""Read deterministic common information on a finite native preparation menu."""
from argparse import ArgumentParser
from fractions import Fraction
from math import log, prod
from pathlib import Path
from runpy import run_path
import gzip
import json


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def evidence(groups):
    """Location-3 probability p, uniform unannounced background, at p=1/4."""
    composition = [tuple(sum(i % 2 == d for i in group) for d in (0, 1))
                   for group in groups]
    n = sum(map(sum, composition)) // 2
    weights = [Fraction(3*a+b, 4*n) for a, b in composition]
    power = prod(Fraction(3*a+b)**(a-b) for a, b in composition)
    entropy = -sum(float(w)*log(w) for w in weights)
    uniform = -sum((len(g)/(2*n))*log(len(g)/(2*n)) for g in groups)
    return dict(classes=groups, donorCounts=composition, entropyAtQuarter=entropy,
                entropyAtHalf=uniform, slopeLogRatio=str(power), slopeDivisor=n,
                slope=log(power)/n)


def flags(cut, side, book, rim, words, sites):
    """A literal decoder. No donor or optional-funding address is used as a setting."""
    def entry(home, page):
        tape = book.get(home, b"")
        if len(tape) < page:
            return None
        slot = tape[page-1] & 7
        site = sites[home]
        return ("issue" if slot < 3 else "receipt", (site["near"]+site["priority"])[slot])

    def door(pair, pattern):
        return words[rim.index(pair)][2] == bytes(62+b for b in pattern)

    if cut == 3:
        return (
            door((19,34), (0,0,1)) and (
                entry(19,4) == ("issue",34) if side == 0 else entry(56,1) == ("receipt",35)),
            door((9,20), (1,0)) and (
                entry(19,3) != ("receipt",8) if side == 0 else entry(6,1) == ("issue",19)),
            door((25,42), (0,1,0,1)) and (
                entry(31,3) == ("receipt",50) if side == 0 else entry(6,3) == ("issue",1)),
        )
    if cut == 5:
        return tuple(door((1,4), (0,1)*cycles) and (
            entry(inside,1) == ("receipt",peer) if side == 0 else entry(4,1) == ("receipt",15))
                     for cycles, inside, peer in ((2,17,32), (3,37,56)))
    return ()


def intersection(left, right, classes):
    """An edge joins two observationally indistinguishable preparations."""
    labels = list(range(len(left)))
    for view in (left, right):
        for group in classes(view):
            linked = {labels[index] for index in group}
            labels = [min(linked) if mark in linked else mark for mark in labels]
    return classes(labels)


def read(directory):
    shared = run_path(str(directory.parent.parent / "shared" / "measure.py"))
    meta = load(directory.parent.parent / "books-202-1500.json.gz")
    sites = {int(h): data for h, data in meta["sites"].items()}
    rims = list(shared["rims"](sites, meta["sink"]))
    tables = {}
    joint = {cut: [[], [], [], []] for cut in (3, 4, 5)}
    for seed, rec in sorted(load(directory / "books.json.gz").items()):
        books = [{int(h): bytes.fromhex(tape) for h, tape in
                  rec["arms"][f"{bg}/{d}"].items()} for bg in range(8) for d in (0, 3)]
        for cut in (3, 4, 5):
            region, rim = rims[cut]
            cohorts = [sorted(set(homes)) for homes in zip(*rim)]
            all_sides = [sorted(region), sorted(set(sites) - region)]
            cohort_keys = [[tuple(book.get(h,b"") for h in homes) for book in books]
                           for homes in cohorts]
            cohorts_full = [shared["side_words"](books, homes) for homes in cohorts]
            regions_full = [shared["side_words"](books, homes) for homes in all_sides]
            common = shared["common"](*cohorts_full)
            regional = shared["common"](*regions_full)
            rows = []
            for book in books:
                doors = []
                for u, v in rim:
                    two = [shared["entries"](book.get(h, b""), peer,
                           sites[h]["near"] + sites[h]["priority"])
                           for h, peer in ((u, v), (v, u))]
                    out, into, order = two[0]
                    assert two[1] == (into, out, bytes(w^1 for w in order))
                    doors.append((out, into, order))
                rows.append(doors)
            classes = shared["classes"]
            ordered = classes([tuple(row[2] for row in doors) for doors in rows])
            separate = classes([tuple(row[:2] for row in doors) for doors in rows])
            net = classes([sum(len(out)-len(into) for out, into, _ in ds) for ds in rows])
            for fine, coarse in zip((regional, common, ordered, separate),
                                    (common, ordered, separate, net)):
                assert shared["refines"](fine, coarse)
            views = dict(interior=regions_full[0], exterior=regions_full[1], region=regional,
                         insideCohort=cohorts_full[0], outsideCohort=cohorts_full[1],
                         cohorts=common, doors=ordered, byDirection=separate, net=net)
            results = {k: evidence(g) for k, g in views.items()}
            # Recompute the intersection on each announced-background domain.
            results["conditional"] = dict(cohorts=[all(
                any(book.get(h,b"") != books[2*m+1].get(h,b"") for h in side)
                for side in cohorts) for m, book in enumerate(books[::2])])
            results["conditional"]["region"] = [
                all(any(book.get(h,b"") != books[2*m+1].get(h,b"") for h in side)
                    for side in all_sides) for m, book in enumerate(books[::2])]
            flags_by_side = [[flags(cut, side, book, rim, words, sites)
                              for book, words in zip(books, rows)] for side in (0, 1)]
            disagreements = [i for i, (inside, outside) in enumerate(zip(*flags_by_side))
                             if inside != outside]
            gates = [[i for i, code in enumerate(flags_by_side[0]) if code[j]]
                     for j in range(len(flags_by_side[0][0]))]
            symbols = [tuple(row[2] for row in ds) for ds in rows]
            enhanced = classes(list(zip(symbols, flags_by_side[0])))
            results["gatedDecoder"] = dict(insideTrue=gates, disagreements=disagreements,
                                           insidePartitionEqualsCohorts=(enhanced == common))
            if seed == "1500":
                assert not disagreements and enhanced == common
            if seed == "1502":
                assert ordered == common == regional
            assert not disagreements and enhanced == common
            for history, fresh in zip(joint[cut], [*cohort_keys, symbols,
                                                  list(zip(symbols, flags_by_side[0]))]):
                history.extend(fresh)
            tables[f"{seed}/{cut}"] = results
    for cut, (left, right, symbols, enhanced) in joint.items():
        common = intersection(left, right, classes)
        assert classes(enhanced) == common
        tables[f"combined/{cut}"] = {name: evidence(groups) for name, groups in
                                    (("cohorts",common),("doors",classes(symbols)))}
    return tables


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("annular_balance", type=Path, nargs="?",
                        default=Path(__file__).resolve().parents[1])
    if not __debug__:
        parser.error("Enable assertions.")
    print(json.dumps(read(parser.parse_args().annular_balance.resolve()), indent=2))
