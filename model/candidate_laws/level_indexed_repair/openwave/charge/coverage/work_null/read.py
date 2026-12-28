"""Separate archived outlet counts from exact forecasts of four proposed work meters."""

import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
EARLIER = runpy.run_path(str(BASE / "read.py"))
ALL_SITES = runpy.run_path(str(BASE / "all_sites/read.py"))


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def pooled(x):
    return F(sum(x), 162)


def signed(x):
    return F(5 * sum(x[::2]) - 4 * sum(x[1::2]), 108)


def work_meters(unit):
    norm = sum(v * v for v in unit)
    return {
        "pooled": lambda x: pooled(x) ** 2 / 2,
        "signed": lambda x: signed(x) ** 2 / 2,
        "six": lambda x: F(sum(v * v for v in x), 2 * norm),
        "indefinite": lambda x: pooled(x) * signed(x) / 2,
        "affine": lambda x: pooled(x),
    }


def plus(x, y):
    return [a + b for a, b in zip(x, y, strict=True)]


def minus(x, y):
    return [a - b for a, b in zip(x, y, strict=True)]


def analyze():
    start, near, priority = EARLIER["MODEL"]["survey"]()
    n = len(near)
    doors = [(i, j) for i, row in enumerate(near) for j, v in enumerate(row) if v >= n]
    assert doors == [(i, 1) for i in range(32, 38)]

    def counts(tapes, word):
        hands = list(start)
        observed = EARLIER["check_window"](tapes, word, near, priority, hands)
        return [observed[i].count(j) for i, j in doors], hands

    source_books = archive(BASE / "books.json.gz")
    site_books = archive(BASE / "all_sites/books.json.gz")
    triples = archive(HERE / "books.json.gz")
    old = ALL_SITES["analyze"]()
    assert old == json.loads((BASE / "all_sites/readings.json").read_text())
    assert set(triples) == set(site_books) | {"cycles"}
    left_unit, _ = counts(source_books["cycle0/0"]["prepTickets"], [0] * 162)
    right_unit, _ = counts(source_books["cycle1/0"]["prepTickets"], [1] * 162)
    meters = work_meters(left_unit)
    sensitivity = Counter()
    result = {}
    for key, triple in triples.items():
        if key == "cycles":
            a, b = [0] * 162, [1] * 162
            left, right = left_unit, right_unit
        else:
            pair = site_books[key]
            a, b = pair["turn"]["grants"], pair["neighbours"]["grants"]
            left, cut_a = counts(pair["turn"]["prep"], a)
            right, cut_b = counts(pair["neighbours"]["prep"], b)
            assert cut_a == cut_b
        twice_a, cut_aa = counts(triple["AA"], a + a)
        mixed, cut_ab = counts(triple["AB"], a + b)
        twice_b, cut_bb = counts(triple["BB"], b + b)
        assert cut_aa == cut_ab == cut_bb
        difference = minus(left, right)
        assert minus(twice_a, mixed) == minus(mixed, twice_b) == difference
        if key == "cycles":
            assert twice_a == plus(left, left) and mixed == plus(left, right)
            assert twice_b == plus(right, right)
        contrasts = {}
        for name, work in meters.items():
            value = work(twice_a) + work(twice_b) - 2 * work(mixed)
            if name != "affine":
                assert value == 2 * work(difference)
            else:
                assert value == 0
            contrasts[name] = str(value)
            if key != "cycles" and value:
                sensitivity[name] += 1
        result[key] = {
            "oneArmCounts": [left, right],
            "doubledAndMixedCounts": [twice_a, mixed, twice_b],
            "contrast": contrasts,
        }
    cycle = result["cycles"]
    assert cycle["contrast"] == {
        "pooled": "0",
        "signed": "1/4",
        "six": "2/365",
        "indefinite": "0",
        "affine": "0",
    }
    assert dict(sensitivity) == {"signed": 3, "six": 5}
    for site in range(n):
        if str(site) not in site_books:
            continue
        left, right = result[str(site)]["oneArmCounts"]
        expected = [int(site == j) - int(j == 32) for j in range(32, 38)]
        assert minus(left, right) == (expected if site > 32 else [0] * 6)
    zero = [0] * len(left_unit)
    calibration = {}
    for name, work in meters.items():
        aa, ab, bb = cycle["doubledAndMixedCounts"]
        k_aa = work(aa) - 2 * work(left_unit) + work(zero)
        k_bb = work(bb) - 2 * work(right_unit) + work(zero)
        k_ab = work(ab) - work(left_unit) - work(right_unit) + work(zero)
        determinant = k_aa * k_bb - k_ab**2
        calibration[name] = {
            "AA_AB_BB": [str(x) for x in (k_aa, k_ab, k_bb)],
            "determinant": str(determinant),
        }
    assert calibration["indefinite"] == {
        "AA_AB_BB": ["1", "3/4", "1/2"],
        "determinant": "-1/16",
    }
    assert calibration["affine"]["AA_AB_BB"] == ["0", "0", "0"]
    assert calibration["six"]["determinant"] == "729/133225"
    return {
        "nativePrograms": 3 * len(triples),
        "cycle": cycle,
        "unitCalibration": calibration,
        "nonzeroLocalContrasts": {key: sensitivity[key] for key in meters},
        "local": {
            key: result[key]
            for key in sorted(site_books, key=int)
            if result[key]["contrast"]["six"] != "0"
        },
        "inverseNorm": old["worstAmplification"],
    }


def card(result):
    entries = result["cycle"]["doubledAndMixedCounts"]
    pairs = [f"{a}, {b}" for a, b in (row[:2] for row in entries)]
    return {
        "label": "Ask which charging-work reading distinguishes the two sources",
        "substrate": "On fresh copies of opening 5007, compare two cycles at 0, one at each site, and two at 1. Each cycle has 162 grants.",
        "observer": "Outlet observers 32 through 37",
        "clock": "Each outlet counts its own issues to collector 40 between the cleared opening and the end of each preparation.",
        "reading": "The six recorded counts have three repeating pairs. Three proposed charging-work meters make different predictions from these same receipts. An independent electric work measurement would distinguish them.",
        "values": [
            {
                "label": "Count pair, twice at 0 / mixed / twice at 1",
                "value": " / ".join(pairs),
            },
            {
                "label": "Predicted work contrast, pooled / signed / six independent",
                "value": " / ".join(
                    result["cycle"]["contrast"][k] for k in ("pooled", "signed", "six")
                ),
            },
            {
                "label": "Local substitutions resolved, signed / six independent",
                "value": " / ".join(
                    str(result["nonzeroLocalContrasts"][k]) for k in ("signed", "six")
                ),
            },
        ],
        "evidence": "work_null/README.md",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    record = parser.parse_args().record
    result = analyze()
    for filename, data in (("readings.json", result), ("card.json", card(result))):
        encoded = json.dumps(data, indent=2) + "\n"
        path = HERE / filename
        if record:
            with path.open("x") as stream:
                stream.write(encoded)
        assert path.read_text() == encoded
    print(
        result["nativePrograms"],
        "native programs verified.",
        result["cycle"]["contrast"],
    )
