"""Test an offset-free Koide condition on paid optical words and flag landings."""

import base64
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import isqrt
from pathlib import Path
import runpy
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parents[3] / "openwave/chamber"
FLAGS = HERE.parent / "flags"


def admits(short, span):
    """With spacings (0,short,span), can a positive mass offset give Q=2/3?"""
    assert 0 < short < span
    return (span + short) ** 2 > 16 * span * short


def above_balance(offset, short, span):
    """Separate 3 sum(m) from 2 (sum sqrt(m))² with exact rational bounds."""
    masses = [Fraction(offset) + value for value in (0, short, span)]
    scale = 10**12
    floors = [isqrt(m.numerator * scale**2 // m.denominator) for m in masses]
    lo = sum(floors)
    lhs = 3 * sum(masses) * scale**2
    assert lhs < 2 * lo**2 or lhs > 2 * (lo + 3) ** 2
    return lhs > 2 * lo**2


def triple_scores(bins):
    triples = list(combinations(sorted(bins), 3))
    up = sum(admits(b - a, c - a) for a, b, c in triples)
    down = sum(admits(c - b, c - a) for a, b, c in triples)
    return len(triples), up, down


def withheld_electron():
    published = runpy.run_path(str(FLAGS / "aliases.py"))
    electron, muon, tau = published["masses"]
    _, dm, dt = published["errors"]
    # Fix the two heavier masses; move only the proposed lightest mass.
    for m, t, low, high in (
        (muon, tau, "0.5108708", "0.5108709"),
        (muon + dm, tau - dt, "0.5105752", "0.5105753"),
        (muon - dm, tau + dt, "0.5111664", "0.5111665"),
    ):
        x, y = Fraction(low), Fraction(high)
        assert above_balance(x, m - x, t - x)
        assert not above_balance(y, m - y, t - y)
    assert Fraction("0.5105752") < electron < Fraction("0.5111665")
    print(
        "Withheld laboratory control: 0.5105752 < predicted electron mass < 0.5111665 MeV."
    )


def optical():
    reader = runpy.run_path(str(CHAMBER / "verify.py"))
    load = reader["load"]
    cases = [case for case in load("concrete-spectrum.json") if case["level"] == 202]
    pages = load("signed-pages.json")
    results = {}
    for case in cases:
        all_bins = []
        for name in ("Ada", "Bea"):
            view = case["views"][name]
            digest = view["signedPageSHA256"]
            raw = zlib.decompress(base64.b64decode(pages[digest]))
            assert sha256(raw).hexdigest() == digest
            words = np.frombuffer(raw, dtype=[("dt", "u1"), ("sample", "<i2")])
            assert len(words) == case["checkedSamples"] == 131072
            dt = words["dt"]
            assert dt[0] == 0 and (dt[1:] > 0).all()
            assert int(dt.sum()) == view["last"] - view["first"]
            all_bins.append(tuple(sorted(reader["recorded_peaks"](words["sample"]))))
        assert all_bins[0] == all_bins[1]
        results[case["arm"]] = all_bins[0]
    (lookup,) = (
        row
        for row in load("spectrum.json")["lookup"]
        if row["level"] == 202 and row["source"] == "fillable"
    )
    bands = lookup["binsInPredictedBands"]["original"]
    selected = tuple(bands[str(n)][0] for n in range(3, 7))
    assert all(len(bands[str(n)]) == 1 for n in range(3, 7))
    assert selected == (6828, 9217, 10323, 10924)
    assert set(selected) <= set(results["fillable"])
    assert triple_scores(selected) == (4, 0, 0)
    # For bounded independent shifts, the extremal gap-minus-threshold
    # contrast fixes the total span and reduces the first gap by 2*error.
    for a, b, c in combinations(selected, 3):
        for gap in (b - a, c - b):
            assert not admits(gap - 2 * 153, c - a)
    assert admits(10924 - 10323 - 2 * 154, 10924 - 6828)
    assert triple_scores(results["fillable"]) == (8436, 624, 269)
    assert results["alreadyFull"] == (9, 14, 47)
    assert triple_scores(results["alreadyFull"]) == (1, 0, 0)
    example = (11286, 11521, 15689)
    assert set(example) <= set(results["fillable"])
    args = example[1] - example[0], example[2] - example[0]
    assert above_balance("2.844", *args) and not above_balance("2.845", *args)
    print("Both paid optical books: 0/4 selected triples pass in either orientation.")
    print("All 38 detected peaks: 624/8436 pass forward, 269/8436 reversed.")


def flag_lifts():
    reader = runpy.run_path(str(FLAGS / "read.py"))
    with gzip.open(FLAGS / "books-202.json.gz", "rt") as stream:
        raw = json.load(stream)
    assert len(raw["stars"]) == 12
    for vertex, star in raw["stars"].items():
        assert len(star["ring"]) == 5
        for j in range(5):
            words = raw["cases"][f"{vertex}/{j}/++/count"]
            reader["validate"](words, raw["rosters"])
            tapes = [words[str(2 * h)] for h in star["ring"]]
            assert reader["count_readout"](tapes) == (j + 2) % 5
    residues = tuple(
        json.loads((FLAGS / "spectrum.json").read_bytes())["twoStepPhaseFifths"]
    )
    assert residues == (0, 2, 3)
    matches = []
    for span in range(2, 19):
        for gap in range(1, span):
            labels = {(a, (a + gap) % 5, (a + span) % 5) for a in residues}
            if labels.intersection(permutations(residues)) and admits(gap, span):
                matches.append((gap, span))
    assert matches == [(1, 18)]
    assert above_balance("0.00886", 1, 18) and not above_balance("0.00888", 1, 18)
    print(
        "60 Level 202 flag landings checked. First compatible conditional lift spans 18/5 turns."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    optical()
    flag_lifts()
    withheld_electron()
