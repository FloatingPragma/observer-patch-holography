"""Read the independent calibration and return counts without the bridge solver."""

import gzip
from hashlib import sha256
from itertools import product
import json
from math import asin, pi, sqrt
from pathlib import Path

from ..bridge_material_holonomy.verify import complete, protected_returns, sector_rungs
from ..protected_native_centre.verify import radius
from ..work_compatible_centre.verify import phase_interval

HERE = Path(__file__).resolve().parent


def fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


def calibration(bank, n):
    assert [entry["path"] for entry in bank] == [[0, 0, 0], [0, 1, 0], [1, 1, 1]]
    reference, error = 0j, 0.0
    for entry in bank:
        gain = entry["gain"]
        assert len(gain) == 2 and sum(gain) == n
        chance = gain[1] / n
        g = sqrt(chance)
        eps = radius(n)
        gerr = max(g - sqrt(max(0, chance - eps)), sqrt(min(1, chance + eps)) - g)
        quadratures = entry["neutral"]
        assert len(quadratures) == 2 and all(
            len(q) == 3 and sum(q) == n for q in quadratures
        )
        overlap = complex(*[(bright - dark) / n for _, bright, dark in quadratures])
        nerr = sqrt(2) * radius(n, span=2)
        reference += g * overlap / 8
        error += (gerr * abs(overlap) + (g + gerr) * nerr) / 8
    return reference, error


def work_bins(arm, work_only, modes, ready):
    for q in arm["terminal"]:
        detectors = [q] if work_only else q
        for detector in detectors:
            for limb, rows in enumerate(detector):
                for row in rows:
                    for count, label in zip(row, modes["states"], strict=True):
                        if count:
                            assert all(
                                b - t
                                == sector_rungs(label[:3], sector)
                                - sector_rungs(modes["inputs"][limb], sector)
                                for b, t, sector in zip(
                                    ready, label[3:5], (1, 0), strict=True
                                )
                            )


def matches_work(control, neutral, n, m):
    expected = neutral["terminal"][0]
    for plus, minus in control["terminal"]:
        for left, right, target in zip(plus, minus, expected, strict=True):
            for s, t, wants in zip(left, right, target, strict=True):
                for a, b, c in zip(s, t, wants, strict=True):
                    assert abs((a + b) / n - c / m) <= radius(n) + radius(m)


def verify(data):
    assert fingerprint(HERE / "DESIGN.md") == data["protocol_sha256"]
    assert data["signed_words"] == [list(w) for w in product((1, -1), repeat=3)]
    assert (
        fingerprint(HERE.parent / "bridge_material_holonomy" / "records.json.gz")
        == data["matched_source_sha256"]
    )
    ready = data["bridge_ready_levels"]
    for offers, placement in data["placements"].items():
        for name, test in placement["tests"].items():
            marks = test["states"]
            origins = test["inputs"]
            for k, start in zip(test["return_indices"], origins, strict=True):
                assert marks[k] == [*start, *ready, 0]
            x, y = test["source_labels"]
            good = [
                i * len(y) + j
                for i, a in enumerate(x)
                for j, b in enumerate(y)
                if a[-1] is True and b[-1] is True
            ]
            assert good == test["accepted_pair_bins"]
            for station in test["stations"]:
                for clock, target in zip(
                    station["clocks"], data["clock_calibration_radians"], strict=True
                ):
                    assert clock["interval"][0] <= target <= clock["interval"][1]
                arms = station["arms"]
                sizes = {key: complete(arm, data, good) for key, arm in arms.items()}
                for label, arm in arms.items():
                    work_bins(arm, label.endswith("_work"), test, ready)
                matches_work(
                    arms["planted_root"],
                    arms["matched_work"],
                    sizes["planted_root"],
                    sizes["matched_work"],
                )
                intervals, neutral_phases = [], []
                for limb, k in enumerate(test["return_indices"]):
                    ref, err = calibration(
                        station["path_calibration"][limb], data["calibration_starts"]
                    )
                    neutral = protected_returns(arms["neutral_reference"], limb, k)
                    n = sizes["neutral_reference"]
                    parked_scale = 1 / (4 * sqrt(2))
                    measured = (
                        complex(*[(plus - minus) / n for plus, minus in neutral[:2]])
                        / parked_scale
                    )
                    assert (
                        abs(measured - ref)
                        <= err + sqrt(2) * radius(n, span=2) / parked_scale
                    )
                    neutral_phases.append(phase_interval(neutral))

                    probe = protected_returns(arms["residual"], limb, k)
                    lo, hi = phase_interval(probe)
                    # The independent path calibration bounds the nominal
                    # supplied reference. The parked-arm check above uses
                    # its own detector bank and sampling tolerance.
                    assert err < abs(ref)
                    allowance = asin(err / abs(ref))
                    lo, hi = lo - allowance, hi + allowance
                    assert -pi / 2 < lo <= hi < pi / 2
                    assert all(
                        not lo <= root <= hi for root in (-2 * pi / 3, 2 * pi / 3)
                    )
                    intervals.append((lo, hi))

                    planted = protected_returns(arms["planted_root"], limb, k)
                    assert planted[2][1] == 0 and planted[2][0] > 0
                    c, d = planted[1]
                    assert abs((c - d) / (c + d) - sqrt(3) / 2) <= radius(c + d, span=2)
                if offers == "3":
                    assert intervals[0][1] < intervals[1][0]
                    assert intervals[0][1] < 0
                else:
                    assert all(-0.03 < lo <= hi < 0.03 for lo, hi in intervals)
                assert intervals[1][0] <= 0 <= intervals[1][1]
                if name == "marked_axial":
                    assert all(lo <= 0 <= hi for lo, hi in neutral_phases)
                elif name == "marked_upper":
                    assert all(hi < 0 for _, hi in neutral_phases)
                else:
                    assert all(0 < lo for lo, _ in neutral_phases)
                print(
                    f"{offers} offers {name}: neutral {neutral_phases}, residual {intervals}"
                )


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
