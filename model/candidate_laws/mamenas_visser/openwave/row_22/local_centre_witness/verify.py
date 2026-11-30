"""Replay the observer comparisons directly from the retained tallies."""

from hashlib import sha256
from math import log, sqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def radius(n, span=1):
    return span * sqrt(log(2 * 65536 / 0.01) / (2 * n)) + 2e-12


def entries(tree):
    if isinstance(tree, int):
        yield tree
    else:
        for branch in tree:
            yield from entries(branch)


def counts_ok(block, starts, bins):
    n = block["accepted"]
    commissioned = block["commissioning_counts"]
    assert sum(commissioned) == starts and sum(commissioned[5:]) == n
    for row in block["counts"]:
        assert sum(entries(row)) == n and len(list(entries(row))) % bins == 0
        assert min(entries(row)) >= 0


def same_joint(a, b, bins, keep_work=False):
    na, nb = a["accepted"], b["accepted"]
    for x, y in zip(a["counts"], b["counts"], strict=True):
        aa, bb = list(entries(x)), list(entries(y))
        if keep_work:
            aa = [sum(aa[i::bins]) for i in range(bins)]
            bb = [sum(bb[i::bins]) for i in range(bins)]
        for u, v in zip(aa, bb, strict=True):
            assert abs(u / na - v / nb) <= radius(na) + radius(nb)


def signed(block, q):
    bright, dark = block["counts"][q]
    return (sum(entries(bright)) - sum(entries(dark))) / block["accepted"]


def calibrate(reference, readings, shots):
    nominal = {key: complex(*value) for key, value in reference.items()}
    fitted = {}
    budget = {}
    for rail, bank in readings.items():
        assert bank.keys() == nominal.keys()
        fitted[rail] = {}
        errors = []
        for key, rows in bank.items():
            assert len(rows) == 2 and all(sum(row) == shots for row in rows)
            z = complex(*[(bright - dark) / shots for _, bright, dark in rows])
            half = radius(shots, span=2)
            difference = z - nominal[key]
            assert max(abs(difference.real), abs(difference.imag)) <= half
            fitted[rail][key] = z
            errors.append(abs(difference) + sqrt(2) * half)
        budget[rail] = sqrt(3) * max(errors)
    return fitted["sensing"], budget["sensing"] + budget["protected"]


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    shots = data["calibration_starts"]
    for offers, placement in data["placements"].items():
        for wait, panel in placement["holds"].items():
            bins = len(panel["work_bin_addresses"])
            ready = data["battery_ready"]
            for i, a, j, b in panel["work_bin_addresses"]:
                assert (i - (ready - a), j - (ready - b)) in ((0, 1), (1, 0))
                assert 2 * ready - a - b == i + j - 1
            summaries = []
            for station in panel["stations"]:
                joined = station["joined_reads"]
                sharp = station["sharp_outer_address"]
                copy = station["copied_local_rail"]
                for bank in [
                    *joined.values(),
                    copy,
                    *(v for g in sharp.values() for v in g.values()),
                ]:
                    counts_ok(bank, data["enrollment_starts"], bins)
                fit, rail_budget = calibrate(
                    panel["posted_reference"],
                    station["rail_transition_calibration"],
                    shots,
                )
                matched = joined["native_matched"]
                parked = joined["native_vs_parked"]
                assert abs(signed(matched, 0) - 1) <= radius(
                    matched["accepted"], span=2
                )
                assert abs(signed(matched, 1)) <= radius(matched["accepted"], span=2)
                # With the parked branch still on the initial rung and
                # zero local debit, only a diagonal transition overlaps.
                forecast = (
                    sum(fit[f"{k}/{i}/{i}/{ready}"] for k in range(3) for i in (0, 1))
                    / 6
                )
                uncertainty = radius(shots, span=2) + radius(parked["accepted"], span=2)
                assert abs(signed(parked, 0) - forecast.real) <= uncertainty
                assert abs(signed(parked, 1) - forecast.imag) <= uncertainty
                for name in (
                    "material_plus",
                    "material_minus",
                    "routing_plus",
                    "routing_minus",
                ):
                    record = joined[name]
                    exp_x = 1 if name.startswith("routing") else 0
                    assert abs(signed(record, 0) - exp_x) <= radius(
                        record["accepted"], span=2
                    )
                    assert abs(signed(record, 1)) <= radius(record["accepted"], span=2)
                    same_joint(matched, record, bins, keep_work=True)
                same_joint(
                    joined["material_plus"], joined["spoof_reference_and_route"], bins
                )
                same_joint(
                    joined["routing_plus"], joined["blind_both_material_rails"], bins
                )
                for q in range(2):
                    for bright, dark in copy["counts"][q]:
                        for x, y in zip(entries(bright), entries(dark), strict=True):
                            assert abs(x - y) / copy["accepted"] <= radius(
                                copy["accepted"], span=2
                            )
                for k, arms in sharp.items():
                    expected = sqrt(3) / 2 * (1 if k == "1" else -1)
                    for arm, setting in arms.items():
                        n = setting["accepted"]
                        target_q = expected if arm.startswith("material") else 0
                        target_x = -0.5 if arm.startswith("material") else 1
                        assert abs(signed(setting, 0) - target_x) <= radius(n, span=2)
                        assert abs(signed(setting, 1) - target_q) <= radius(n, span=2)
                summaries.append(
                    f"parked X,Y=({signed(parked, 0):+.6f},{signed(parked, 1):+.6f}) "
                    f"calibrated ({forecast.real:+.6f},{forecast.imag:+.6f}), "
                    f"native Y={signed(matched, 1):+.6f}, "
                    f"material X={signed(joined['material_plus'], 0):+.6f}, "
                    f"rail calibration ≤{rail_budget:.6f}"
                )
            print(f"{offers} offers, {wait} sweeps | " + " | ".join(summaries))


if __name__ == "__main__":
    verify(json.loads((HERE / "records.json").read_text()))
