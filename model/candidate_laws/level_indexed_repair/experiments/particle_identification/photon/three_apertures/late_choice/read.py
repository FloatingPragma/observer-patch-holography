"""Exact fixed-loader limits on the delayed 1940 aperture records and masked chamber."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import product
import json
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
APERTURE = HERE.parent
JOURNALS = APERTURE.parent / "phase_pairs/chamber/loading/step/journals"
probe = run_path(str(JOURNALS / "whole.py"))
u = F(1, 12)
# Sum of signs on the distinct ordered thirteen-bit words at each hit count.
# In lexicographic order use the indicated sign on the first |count| words;
# the remaining words ask for the independently measured zero standard.
SIGNS = (-1, 1, 77, 286, 715, 1281, 1714, 1714, 1286, 711, 279, 76, 11, 0)


def archives():
    chamber = probe["book"](JOURNALS.parent / "books.json.gz")
    gain = 3 * probe["G"] * probe["T"]
    amplitude = probe["numerator"](chamber["imag-plus"]) / gain
    assert abs(amplitude - F(256)) < F(1, 100)
    assert probe["numerator"](chamber["imag-minus"]) / gain == -amplitude
    assert not probe["numerator"](chamber["real-plus"])
    original = probe["book"](APERTURE / "books.json.gz")
    data = json.loads(gzip.decompress((HERE / "late.json.gz").read_bytes()))
    assert set(data) == {"15", "16"} and data["15"] == data["16"]
    rows = data["15"]
    for mask in range(8):
        assert rows[f"dark/{mask}"]["pages"] == original["books"]["dark/0"]
        assert rows[f"dark/{mask}"]["launch"] == {}
    hits = Counter()
    for sector, sense in product(range(6), (1, -1)):
        arm = [rows[f"{sector}/{sense}/{m}"] for m in range(8)]
        assert all(row["launch"] == arm[0]["launch"] for row in arm)
        assert set(arm[0]["launch"]) == {"1940", "2035"}
        assert sum(len(x) // 2 for x in arm[0]["launch"].values()) == 2
        active = 1 << (sector - 2) if sense == -1 and sector in (2, 3, 4) else 0
        for mask, row in enumerate(arm):
            assert row["pages"] == original["books"][f"{sector}/{sense}/{mask}"]
            assert row["pages"] == arm[active if mask & active else 0]["pages"]
            assert row["opened"] == [
                v for i, v in enumerate(original["mouths"]) if mask & 1 << i
            ]
            _, inc = probe["phase"]["decode"](row["pages"], original["rosters"])
            assert inc[160] == ([417, 167] if mask & active else [167])
            hits[mask] += int(inc[160][0] == 417)
        for left, right in ((1, 2), (1, 4), (2, 4)):
            block = [arm[m]["pages"] for m in (0, left, right, left | right)]
            assert (block[0] == block[1] and block[2] == block[3]) or (
                block[0] == block[2] and block[1] == block[3]
            )
    assert hits == {i: i.bit_count() for i in range(8)}
    return F(amplitude)


def probabilities(p, n):
    return [comb(n, k) * p**k * (1 - p) ** (n - k) for k in range(n + 1)]


def maximum(n, amplitude):
    # For fixed zero single-mouth means, let (s+1)/2 spend at most 1/2 of
    # the single probability. The pair/single likelihood ratio grows in k.
    singles = probabilities(u, n)
    pairs = probabilities(2 * u, n)
    budget = F(1, 2)
    signs = [F(-1)] * (n + 1)
    for k in reversed(range(n + 1)):
        take = min(budget, singles[k])
        signs[k] += 2 * take / singles[k]
        budget -= take
    assert budget == 0 and sum(a * b for a, b in zip(signs, singles)) == 0
    assert all(pairs[k] / singles[k] < pairs[k + 1] / singles[k + 1] for k in range(n))
    return 2 * u * amplitude * sum(a * b for a, b in zip(signs, pairs))


def deterministic(p, amplitude):
    assert all(abs(count) <= comb(13, k) for k, count in enumerate(SIGNS))
    return (
        amplitude
        * p
        * sum(count * p**k * (1 - p) ** (13 - k) for k, count in enumerate(SIGNS))
    )


def check():
    amplitude = archives()
    upper = maximum(12, amplitude)
    relaxed = maximum(13, amplitude)
    pair = deterministic(2 * u, amplitude)
    assert deterministic(0, amplitude) == deterministic(u, amplitude) == 0
    ideal_squared = F(128**2, 27)
    assert 0 < upper < pair <= relaxed
    assert upper**2 < ideal_squared < pair**2
    # Charge every warm-up exposure; they return zero on all four settings.
    block = pair * F(1987, 2000)
    assert block**2 > ideal_squared
    print(
        "192 delayed-choice exposures, 16 paid blanks; 55-observer words and 36 four-arm identities per collar"
    )
    print("Masked chamber standard:", float(amplitude))
    print("12- and 13-history sharp continuous bounds:", float(upper), float(relaxed))
    print("Deterministic 13-history control: blank and single = 0; pair =", float(pair))
    print("2,000-enrollment block, including 13 cold starts:", float(block))


if __name__ == "__main__":
    assert __debug__
    check()
