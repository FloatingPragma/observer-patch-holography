"""Find the smallest guarded drive and compare two actual six-grant programmes."""

import gzip
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
guard = run_path(str(HERE / "guard.py"))
cold = guard["cold"]
decode, score, subtract = (cold[k] for k in ("decode", "score", "subtract"))
recipes = {"positive": "WWWWWM", "negative": "LLLLLT"}
x, y = guard["x"], guard["y"]
weights = {"W": 5, "M": 1, "L": -5, "T": -1}
field = {"C": 0, "W": 2, "M": 1, "J": 0, "K": 0, "L": -2, "R": 0, "T": -1}


def smallest(work, r_reading):
    """Compare equal-budget positive recipes on the eight-worker calibration only."""
    gx = subtract(work["W"], work["T"])
    gy = subtract(work["LR"], work["TT"])

    # Reciprocity makes the field measured while R is driven a calibration
    # of R's response when each of the other inlets is driven.
    def bind(recipe):
        return tuple(sum(column[k] for k in recipe) for column in (gy, r_reading, gx))

    options = "WMLKRT"
    for n in range(1, 7):
        by_null = {}
        contrasts = set()
        for recipe in combinations_with_replacement(options, n):
            side, boundary, reference = bind(recipe)
            existing = by_null.setdefault((side, boundary), [])
            for prev, ref in existing:
                if reference != ref:
                    first, last = (recipe, prev) if reference > ref else (prev, recipe)
                    contrasts.add(("".join(sorted(first)), "".join(sorted(last))))
            existing.append((recipe, reference))
        if n < 6:
            assert not contrasts
        else:
            assert contrasts == {("MWWWWW", "LLLLLT")}
    only_four = guard["setting"]({**work, "R": r_reading})
    assert only_four == {"W": 569, "T": -84, "L": -475, "R": -10}


attachments = {"K": 32674404, "W": 32674377}


def acquire(cases):
    native = run_path(str(HERE / "acquire.py"))
    archive = cold["prior"]["r"]["load"](HERE.parents[1] / "books.json.gz")
    result = {}
    for name in ("eight", "opposite", "nine"):
        m = native["Mount"](
            name == "nine", "opposite" if name == "opposite" else "pulse", archive
        )
        work, ready = guard["data_and_ready"](cases[name])
        initial = [ready[u] for u in m.workers]
        pairs = result[name] = {}
        if name == "eight":
            pairs["R"], _, _ = m.trial(initial, "R")
            smallest(work, decode(cases[name], pairs["R"], ready))
        for key, recipe in recipes.items():
            pairs[key], _, _ = m.trial(initial, recipe, commission=True)
    for anchor, leaf in attachments.items():
        m = native["Mount"](True, "pulse", archive, attachment=(anchor, leaf))
        setup, start, _ = m.trial(m.start, "".join(m.sites), commission=True)
        case = {
            "sites": m.sites,
            "priority": m.roster,
            "doors": dict(zip(m.workers, m.start, strict=True)),
            "setup": setup,
        }
        for key, recipe in recipes.items():
            case[key], _, _ = m.trial(start, recipe, commission=True)
            if anchor == "W":
                case[key + "_cycle"], _, _ = m.trial(start, recipe)
        result[anchor] = case
    return result


def paid_arms(case, result, ready):
    ends = []
    counts = {}
    for key, recipe in recipes.items():
        sample = result[key]
        assert sample["recipe"] == recipe and sample["repetitions"] == 1
        ends.append(decode(case, sample, ready, commissioning=True))
        counts[key] = {
            k: Counter(bytes.fromhex(sample["books"][str(u)]))
            for k, u in case["sites"].items()
        }
    differences = {
        k: [counts["positive"][k][j] - counts["negative"][k][j] for j in range(3)]
        for k in case["sites"]
    }
    return ends[0] == ends[1], differences


def check_attachment(anchor, case, original):
    leaf = attachments[anchor]
    assert case["sites"] == original["sites"] | {"A": leaf}
    assert set(cold["chart"](leaf)) & set(original["sites"].values()) == {
        original["sites"][anchor]
    }
    opening = {int(k): v for k, v in case["doors"].items()}
    assert case["doors"] == original["doors"] | {str(leaf): 0}
    assert case["setup"]["recipe"] == "CWMJKLRTA"
    ready = decode(case, case["setup"], opening, commissioning=True)
    same, observed = paid_arms(case, case, ready)
    leaf_books = [bytes.fromhex(case[cmd]["books"][str(leaf)]) for cmd in recipes]
    leaf_receipts = [sum(event >= 3 for event in tape) for tape in leaf_books]
    if anchor == "K":
        assert leaf_receipts == [0, 0]
        assert same and all(
            observed[k] == [n] * 3 for k, n in (field | {"A": 0}).items()
        )
        print(
            "Held K aperture: same terminal doors, unit 3, zero at K and its new neighbour."
        )
    else:
        assert not same and leaf_receipts == [3, 1]
        payments = {}
        for key, recipe in recipes.items():
            cycle = case[key + "_cycle"]
            assert cycle["recipe"] == recipe
            payments[key] = decode(case, cycle, ready)
        direct = subtract(payments["positive"], payments["negative"])
        # The new leaf has two collecting doors. Its response is v_W/3.
        # From the old aperture its return is one new injection at W.
        old, _ = guard["data_and_ready"](original)
        added = Fraction(field["W"]) / (3 - old["W"]["W"])
        predicted = {k: field[k] + added * v for k, v in old["W"].items()}
        assert direct == predicted | {"A": added}
        assert score(y, direct) / score(x, direct) == Fraction(26, 2917)
        print(
            "Held W aperture: different terminal doors. Restored-cycle unit",
            score(x, direct),
            "side residual",
            score(y, direct),
            "new neighbour",
            direct["A"],
        )


def check(cases, books):
    assert set(books) == {"eight", "opposite", "nine"} | set(attachments)
    for name in ("eight", "opposite", "nine"):
        result = books[name]
        case = cases[name]
        work, ready = guard["data_and_ready"](case)
        if name == "eight":
            assert result["R"]["recipe"] == "R"
            smallest(work, decode(case, result["R"], ready))
        assert set(result) == set(recipes) | ({"R"} if name == "eight" else set())
        same, differences = paid_arms(case, result, ready)
        assert same and all(len(set(d)) == 1 for d in differences.values())
        observed = {k: d[0] for k, d in differences.items()}
        assert observed == (field | ({"A": 0} if name == "nine" else {}))
        assert score(x, observed) == 3 and score(y, observed) == observed["R"] == 0

        # Direct calibration: each old recipe listens to the two six-grant sources.
        # Interchange source and receiver on the separately measured recipe cycles.
        reverse = {}
        for word in cold["words"]:
            row = case["shots"][word]
            direct = sum(observed[k] for k in row["recipe"])
            reverse[word] = score(weights, decode(case, row, ready))
            assert direct == reverse[word]
        differences = cold["component_differences"](reverse)
        assert differences == [2, -1, 1, 3, 0]
        assert [Fraction(v, 3) for v in differences] == cold["targets"]
        print(
            name,
            "six grants per arm, same terminal worker doors, unit 3, held",
            *differences,
        )

    for anchor in attachments:
        check_attachment(anchor, books[anchor], cases["eight"])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"], ["--record"]):
        raise SystemExit("Enable assertions. --acquire reruns the native payments.")
    cases = guard["archive"](HERE / "books.json.gz")
    path = HERE / "compact.json.gz"
    if sys.argv[1:]:
        raw = json.dumps(acquire(cases), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    check(cases, guard["archive"](path))
