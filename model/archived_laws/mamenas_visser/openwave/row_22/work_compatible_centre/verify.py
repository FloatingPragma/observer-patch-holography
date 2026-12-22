"""Read the deposited work and phase counts without the native replay."""

from cmath import exp
import gzip
from hashlib import sha256
from itertools import chain, product
import json
from math import atan2, pi
from pathlib import Path

from ..protected_native_centre.verify import radius, rate_interval

HERE = Path(__file__).resolve().parent


def tally_ok(bank, starts, midpoint):
    fills = bank["commissioning_counts"]
    assert all(sum(f) == starts for f in fills)
    admits = [sum(f[5:]) for f in fills]
    filled = min(admits)
    assert bank["unused_enrolled_slots"] == [a - filled for a in admits]
    n = bank["accepted"]
    assert filled == n + bank["discarded_total_rung_checks"]
    assert abs(n / filled - 0.5) <= radius(filled)
    for quadrature in bank["counts"]:
        leaves = chain.from_iterable(chain.from_iterable(quadrature))
        observed = chain.from_iterable(leaves) if midpoint else leaves
        assert sum(observed) == n


def ready_lamps(bank, ready, limb=None, midpoint=False):
    keep = range(2) if limb is None else (limb,)
    results = []
    for read in bank["counts"]:
        row = []
        for lamp in read:
            if midpoint:
                row.append(sum(word[ready[i]] for i in keep for word in lamp[i]))
            else:
                row.append(sum(lamp[i][ready[i]] for i in keep))
        results.append(tuple(row))
    return results


def contrast(table):
    return complex(*[(x - y) / (x + y) for x, y in table[:2]])


def phase_interval(table):
    bounds = []
    for bright, dark in table[:2]:
        low, high = rate_interval(dark, bright + dark)
        bounds.append((1 - 2 * high, 1 - 2 * low))
    candidates = [atan2(y, x) for x, y in product(*bounds)]
    return min(candidates), max(candidates)


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    for offers, panel in data["placements"].items():
        phase = panel["predicted_common_phase"]
        target = panel["root_sign"] * 2 * pi / 3
        ready = panel["work_ready_outputs"]
        for word, index in zip(data["input_words"], ready, strict=True):
            assert data["ordered_rung_words"][index] == word
            assert word[0] + word[2] == word[1] + word[3] == 1
        for station in panel["stations"]:
            final = station["complete_final"]
            copied = station["midpoint_work_copied"]
            for bank in final.values():
                tally_ok(bank, data["starts_per_fill"], midpoint=False)
            tally_ok(copied, data["starts_per_fill"], midpoint=True)
            # The two logical inputs independently see the same scalar in
            # the registered ready bin. The parked calibration is separate.
            for arm in ("marked_forward_adjoint", "protected_forward_adjoint"):
                for limb in range(2):
                    table = ready_lamps(final[arm], ready, limb)
                    assert abs(contrast(table) - exp(1j * phase)) <= 2 * radius(
                        min(sum(row) for row in table[:2]), span=2
                    )
            table = ready_lamps(final["marked_forward_adjoint"], ready)
            phase_low, phase_high = phase_interval(table)
            assert phase_low <= phase <= phase_high
            reference_low, reference_high = station["root_reference_clock"]["interval"]
            assert phase_high < reference_low or reference_high < phase_low
            assert reference_low <= target <= reference_high
            assert abs(
                sum(table[0]) / final["marked_forward_adjoint"]["accepted"]
                - panel["final_all_zero_meter_probability"]
            ) <= radius(final["marked_forward_adjoint"]["accepted"])
            target_index = 2 if panel["root_sign"] == 1 else 3
            calibrated = ready_lamps(final["installed_cubic"], ready)
            assert calibrated[target_index][1] == 0
            bright, dark = table[target_index]
            p_low, p_high = rate_interval(dark, bright + dark)
            assert 0 < p_low <= (1 - (exp(1j * (phase - target))).real) / 2 <= p_high
            bare = ready_lamps(final["forward_protected"], ready)
            assert bare[0][1] == 0
            copied_table = ready_lamps(copied, ready, midpoint=True)
            copied_value = contrast(copied_table)
            assert abs(
                copied_value - complex(*panel["copied_read_prediction"])
            ) <= 2 * radius(min(sum(row) for row in copied_table), span=2)
            assert abs(copied_value) < 0.6
            reordered = contrast(ready_lamps(final["forward_half_order_swap"], ready))
            assert abs(reordered) < 0.6
            clear = contrast(ready_lamps(final["clear_forward_adjoint"], ready))
            assert abs(clear - contrast(table)) > 0.5
            native_signal = contrast(table)
            print(
                f"{offers} offers, {panel['wait']} sweeps | common {atan2(native_signal.imag, native_signal.real):+.8f} "
                f"[{phase_low:+.8f},{phase_high:+.8f}], "
                f"target dark {dark}/{bright + dark}, visibility copied {abs(copied_value):.6f}, "
                f"half-order restart {abs(reordered):.6f}"
            )


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
