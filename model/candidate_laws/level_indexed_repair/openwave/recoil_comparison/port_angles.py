"""Angular resolution of the stated three-gateway dictionary on paid paths."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from math import isqrt
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from ports import GATEWAYS, LEAN  # noqa: E402
from screen import _icosahedron_points  # noqa: E402

ARCHIVE = LAW / "experiments/local_service/screening/neutral_field/spatial_response"
flight = runpy.run_path(str(ARCHIVE / "read.py"))["flight"]
DENOM = 10**20
ROOT = isqrt(5 * DENOM**2)
assert ROOT**2 < 5 * DENOM**2 < (ROOT + 1) ** 2
# Verified rational enclosure of r-1 = (3-√5)/2.
EXTRA_LO = F(3 * DENOM - ROOT - 1, 2 * DENOM)
EXTRA_HI = F(3 * DENOM - ROOT, 2 * DENOM)
ANCHOR = F("0.511")


def interval(length, returns):
    return (length + returns * EXTRA_LO, length + returns * EXTRA_HI)


def mounted_margins():
    # Corresponding bin edge that the strict lower or upper mass bound must clear.
    settings = [
        ("proton lower", 1835, 3, F("938.25"), True),
        ("proton upper", 1834, 6, F("938.35"), False),
        ("neutron lower", 1836, 7, F("939.55"), True),
        ("neutron upper", 1838, 2, F("939.65"), False),
    ]
    margins = {}
    for name, length, returns, edge, lower in settings:
        lo, hi = (ANCHOR * v for v in interval(length, returns))
        clearance = (lo - edge) / lo if lower else (edge - hi) / hi
        margins[name] = clearance * 10**6
    assert F("5.2136") < min(margins.values()) < F("5.2137")
    return {name: round(float(ppm), 4) for name, ppm in margins.items()}


def first_inside(low_mass, high_mass, max_length, isolated):
    """Earliest length reaching the open target interval, with a certified threshold."""
    low, high = low_mass / ANCHOR, high_mass / ANCHOR
    for length in range(1, max_length + 1):
        # At a fixed length, the value is strictly increasing with the return count.
        if F(length) > high:
            break
        top = (length + 1) // 2 if isolated else length
        k = max(0, (low - length) // EXTRA_HI)
        for returns in range(k, min(k + 3, top + 1)):
            a, b = interval(length, returns)
            if b <= low or a >= high:
                continue
            assert low < a <= b < high
            return length, returns
    raise ValueError("No threshold in the tested length range")


def survey():
    points = _icosahedron_points()[[LEAN[i] for i in GATEWAYS]]
    gram = points @ points.T
    assert GATEWAYS == (0, 1, 7)
    assert np.allclose(
        gram, np.eye(3) + (1 - np.eye(3)) / np.sqrt(5), atol=1e-13, rtol=0
    )
    return list(GATEWAYS)


def paths():
    totals = Counter()
    winner = None
    for file in sorted(ARCHIVE.glob("books-*.json.gz")):
        bank = json.loads(gzip.decompress(file.read_bytes()))
        runs = [("blank", bank["blank"])]
        for name, doses in bank["exposures"].items():
            for dose, arms in doses.items():
                for arm_id, arm in enumerate(arms):
                    runs.append((f"{name}/{dose}/{arm_id}", arm["probes"]))
        for case, train in runs:
            for idx, tape in enumerate(train, 1):
                path = flight(tape, bank["doors"], bank["intake"])
                payers = [step // 3 for step in path]
                assert bank["doors"][payers[-1]][path[-1] % 3] == len(bank["doors"])
                # Only triples with two working neighbours have two compared working bearings.
                back = [a == b for a, b in zip(payers, payers[2:])]
                assert not any(a and b for a, b in zip(back, back[1:]))
                k = sum(back)
                lo, hi = interval(len(back), k)
                totals.update(flights=1, same=k, different=len(back) - k)
                if winner is None or winner[0] < lo:
                    winner = (lo, hi, file.name, case, idx, len(path), k, len(back) - k)
                else:
                    assert hi <= winner[0] or (lo, hi) == winner[:2]
    assert totals == {"flights": 2144, "same": 11694, "different": 50880}
    assert winner[2:] == ("books-6265-reversed.json.gz", "sum/5/0", 4, 129, 26, 101)
    return dict(
        **totals,
        longest=dict(
            bank=winner[2],
            case=winner[3],
            flight=winner[4],
            payments=winner[5],
            returns=winner[6],
            different=winner[7],
            maximumShiftRatioUpper=str(winner[1]),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Working gateways", survey())
    print(paths())
    print("One-sided calibration margins (ppm)", mounted_margins())
    expected = {
        F("938.3"): [(1332, 1329), (1542, 1544)],
        F("939.6"): [(1333, 1335), (1545, 1547)],
    }
    for mass, outcomes in expected.items():
        for isolated, expected_lengths in zip((False, True), outcomes, strict=True):
            under = first_inside(mass - F("0.05"), mass, 1600, isolated)
            over = first_inside(mass, mass + F("0.05"), 1600, isolated)
            assert (under[0], over[0]) == expected_lengths
            print(
                float(mass),
                "no consecutive returns" if isolated else "free words",
                under,
                over,
            )
