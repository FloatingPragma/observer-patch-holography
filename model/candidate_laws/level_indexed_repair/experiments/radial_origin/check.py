"""Calibrate the radial origin on three entries and reserve the fourth.

Reads each observer's signed impulse words independently. The abscissae are
relative aperture positions in units of their first gap: 0, 1, 3 and 7.
"""

from base64 import b64decode
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys
import zlib

CHAMBER = Path(__file__).resolve().parents[2] / "openwave" / "chamber"
sys.path.insert(0, str(CHAMBER))
from read import ERR, decode

# Rounded OUT from the deterministic per-energy bound in chamber/read.py.
ERROR = F(2334, 1_000_000)
GAIN = 2**23 - 1
GATES = ("site/16", "site/32", "site/64", "site/128")


def inverse_square_ratio(d):
    # Ratio of two successive work differences for potential -A/(d+x)^2.
    return 4 * d**2 * (d + 2) / ((2 * d + 1) * (d + 3) ** 2)


def deeper_ratio(d):
    return 2 * (d + 5) * (d + 1) ** 2 / ((d + 2) * (d + 7) ** 2)


def centre_bracket(ratio):
    # For positive d, the ratio increases strictly from 0 to 2.
    # On these tapes [0, 4] already brackets every possible crossing.
    lo, hi = F(0), F(4)
    assert inverse_square_ratio(lo) < ratio < inverse_square_ratio(hi)
    for _ in range(48):
        mid = (lo + hi) / 2
        if inverse_square_ratio(mid) < ratio:
            lo = mid
        else:
            hi = mid
    return lo, hi


def forecast(first_three):
    first, second, third = first_three
    w, v = second - first, third - second
    # Conservative interval arithmetic includes all errors, also when differences
    # share the middle entry. No fourth reading is an input to this function.
    ratio = ((v - 2 * ERROR) / (w + 2 * ERROR), (v + 2 * ERROR) / (w - 2 * ERROR))
    assert 0 < ratio[0] <= ratio[1] < 2
    d1 = [3 * q / (2 - q) for q in ratio]
    d2 = [centre_bracket(ratio[0])[0], centre_bracket(ratio[1])[1]]

    def interval(r1, r2):
        return ((v - 2 * ERROR) * r1, (v + 2 * ERROR) * r2)

    coulomb = interval(*(2 * (d + 1) / (d + 7) for d in d1))
    steep = interval(*(deeper_ratio(d) for d in d2))
    return d1, coulomb, steep


def check_arm(arm):
    own = {}
    for name, book in arm["books"].items():
        words = decode(book)
        tape = zlib.decompress(b64decode(book["compactBook"]))
        energies = []
        stamps = []
        for gate in GATES:
            j = 2 * arm["settings"].index(gate)
            full, half = words[j : j + 2]
            energies.append(F(8192 * (8 * half - full), 3 * GAIN))
            end = book["gateEnd"] + (2 + 24 * (j + 2)) * book["frameEntries"]
            credit = sum(word >= 3 for word in tape[:end])
            assert credit == book["commissionAndWordEndCredits"][j + 2]
            stamps.append(credit)
        own[name] = (energies, stamps)
    energies, _ = own["Ada"]
    assert energies == own["Bea"][0]
    centre, predicted, steep = forecast(energies[:3])
    held = energies[3] - energies[2]
    band = (held - 2 * ERROR, held + 2 * ERROR)
    # An actual common calibration witness: take the first three measured energy
    # centres exactly and verify the fourth SINGLE energy within its own error.
    w, v = energies[1] - energies[0], energies[2] - energies[1]
    q = v / w
    d = 3 * q / (2 - q)
    strength = w * d * (d + 1)
    offset = energies[0] + strength / d
    witness = offset - strength / (d + 7)
    assert abs(witness - energies[3]) <= ERROR
    assert predicted[0] <= witness - energies[2] <= predicted[1]
    # Independent check suggested by the sketch team. With sorted, disjoint
    # energy intervals each four-reading cross-ratio is monotone in each input.
    # A fractional-linear response has the cross-ratio of the aperture positions.
    a, b, c = energies[:3]
    fourth = (9 * (c - b) * a - 7 * (c - a) * b) / (9 * (c - b) - 7 * (c - a))
    assert fourth == witness
    boxes = [(e - ERROR, e + ERROR) for e in energies]
    assert all(boxes[i][1] < boxes[i + 1][0] for i in range(3))
    cross = [(c - a) * (d - b) / ((d - a) * (c - b)) for a, b, c, d in product(*boxes)]
    assert min(cross) <= F(9, 7) <= max(cross)
    # For the squared-distance rival q < 5/7 forces d < 3, by monotonicity.
    # Its cross-ratio is (9/7)*(1 - 4/((2*d+7)*(2*d+4))) < 81/65 there.
    assert (v + 2 * ERROR) / (w - 2 * ERROR) < F(5, 7) == inverse_square_ratio(F(3))
    assert F(81, 65) < min(cross)
    assert steep[1] < band[0]
    # A linear potential has the same slope on each interval.
    assert 4 * (w - 2 * ERROR) > band[1]
    return dict(
        arm=arm["label"],
        level=arm["level"],
        clocks={name: stamps for name, (_, stamps) in own.items()},
        inner_radius_in_first_gaps=list(map(float, centre)),
        inverse_distance=list(map(float, predicted)),
        inverse_squared_distance=list(map(float, steep)),
        reserved_work=list(map(float, band)),
        cross_ratio=list(map(float, (min(cross), max(cross)))),
        witness_error=float(abs(witness - energies[3])),
    )


def run():
    assert float(ERROR) >= ERR
    data = (CHAMBER / "books.json").read_bytes()
    assert (
        sha256(data).hexdigest()
        == "9ffb41b5e8240bbe595c10228352a22fbe6d7e99e9eb6865f76c38bb1cdf4983"
    )
    arms = json.loads(data)["arms"]
    result = [check_arm(arm) for arm in arms]
    assert len(result) == 8
    assert {(r["arm"], r["level"]) for r in result} == {
        (arm, level)
        for arm in (
            "original",
            "doubled",
            "grating also doubled",
            "shifted energy zero",
        )
        for level in (4, 202)
    }
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
