"""Read a fair source mixture from funded gates and three independent local assays."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = {"fifth-receipt": 4, "issue/1": 1, "issue/2": 1, "receipt/1": 1, "receipt/2": 1}
B = {"peer-stamp": 4, "eleven-first": 1, "two-defer": 3}


def histogram(weights, readings):
    result = Counter()
    for mask, count in weights.items():
        result[readings[mask]] += count
    return result


def likelihood_ratio(left, right):
    """The fair-mixture information in nats is ln(result)/(2 * sum(left))."""
    assert sum(left.values()) == sum(right.values()) > 0
    product = Fraction(1)
    for value in left.keys() | right.keys():
        a, b = left[value], right[value]
        if a:
            product *= Fraction(2 * a, a + b) ** a
        if b:
            product *= Fraction(2 * b, a + b) ** b
    return product


def class_labels(cells):
    labels = {mask: i for i, cell in enumerate(cells) for mask in cell}
    assert set(labels) == set(range(16)) and sum(map(len, cells)) == 16
    return labels


def run(folder):
    source = run_path(str(folder / "read.py"))
    load = source["FINE"]["load"]
    added = load(folder.parent / "receipts.json.gz")
    same = json.loads((folder.parent / "boundary_swap/continuations.json").read_text())
    matched = {"openingDifferences": [], "continuationDifferences": []}
    bounded = folder.parents[4] / "boundary_record"
    early = load(bounded / "books.json.gz")["localClasses"]["annulus"]
    short = load(bounded / "short.json.gz")
    programmes, output = {}, {}
    for arm, (atoms, pairs, cells) in source["acquire_menu"]().items():
        menu = {}
        for mask, gate in atoms:
            menu.setdefault(gate, []).append(mask)
        menu["two-defer"] = []  # acquire_menu checked every non-admission
        menu["fifth-receipt"] = []
        for mask in range(16):
            row = added[f"{arm}/{mask}/fifth-receipt"]
            receipts = row["herald"]["sourcesAt4"]
            active = receipts == [13, 13, 15]
            assert active or receipts == [13, 15]
            assert active == row["immediate"] == (mask == 12)
            if active:
                menu["fifth-receipt"].append(mask)
            assert same[f"1500/{mask}/{arm}"]["early"] == {
                **matched,
                "ungated": matched,
            }

        for name, programme in (("A", A), ("B", B)):
            assert sum(programme.values()) == 8
            assert (
                sum(programme.get(g, 0) for g in ("peer-stamp", "fifth-receipt")) == 4
            )
            counts = Counter()
            for gate, n in programme.items():
                counts.update({mask: n for mask in menu[gate]})
            assert sum(counts.values()) == 8  # from 8 sweeps of 16 placements
            assert programmes.setdefault(name, counts) == counts
        p, q = programmes["A"], programmes["B"]
        assert p == {2: 1, 3: 1, 10: 1, 11: 1, 12: 4}
        assert q == {6: 1, 7: 1, 8: 4, 14: 1, 15: 1}
        margins = source["FINE"]["marginals"]
        assert [margins([w[m] for m in range(16)]) for w in (p, q)] == [
            [2, 4, 4, 6]
        ] * 2
        assert [margins([w[m] for m in range(16)]) for w in (p + p, p + q, q + q)] == [
            [4, 8, 8, 12]
        ] * 3

        def check(label, readings, expected):
            left, right = [histogram(w, readings) for w in (p, q)]
            ratio = likelihood_ratio(left, right)
            assert ratio == expected, (arm, label, ratio)
            middle = histogram(p + q, readings)
            for key in left.keys() | right.keys():
                # Every fixed per-trial meter has zero discrete second difference.
                assert 2 * middle[key] == (left + left)[key] + (right + right)[key]
            output[f"{arm}/{label}"] = {
                "A": dict(sorted(left.items())),
                "B": dict(sorted(right.items())),
                "exp16InformationNats": str(ratio),
            }

        # Each numerical ID compares full local records in one dictionary.
        for site, index, expected in (
            (4, 0, 2**16 if arm == "annulus" else 2**8),
            (43, 1, 2**8 if arm == "annulus" else 1),
        ):
            labels = {m: pair[index] for (m, _), pair in zip(atoms, pairs, strict=True)}
            check(str(site), labels, expected)
        shared = [[atoms[i][0] for i in c] for c in cells]
        check(
            "shared",
            class_labels([sorted(set(c)) for c in shared]),
            2**8 if arm == "annulus" else 1,
        )
        if arm == "annulus":
            binary_product = Fraction(2**24, 3**12)
            check(
                "103Window",
                {m: short[str(m)]["early103"] for m in range(16)},
                binary_product,
            )
            check("47Early", class_labels(early["47"]["early"]), binary_product)
            check("103EarlyPrefix", class_labels(early["103"]["early"]), 2**8)
            check("229EarlyPrefix", class_labels(early["229"]["early"]), 1)
            _, _, _, _, nets, _ = source["CROSSED"]["QUAD"]["observed"]()
            check("43Net13Doors", nets[2], 2**16)
            check("43Net15Doors", nets[3], 1)
            assert [histogram(w, nets[2]) for w in (p, q)] == [{1: 8}, {0: 4, 2: 4}]
            assert [histogram(w, nets[3]) for w in (p, q)] == [{0: 2, 1: 6}] * 2
    return output


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path, default=HERE.parent, help="directory containing read.py"
    )
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(run(args.source.resolve()), indent=2, sort_keys=True) + "\n"
    file = HERE / "midpoint.json"
    if args.record:
        file.write_text(data)
    assert file.read_text() == data
    print(
        "Verified matched funded blocks and the annular and baseline readings of the fair source mixture."
    )
