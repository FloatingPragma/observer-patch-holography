"""Decode the joined phase and independent work receipts."""

from cmath import phase, rect
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def error(n, spread=1):
    return spread * sqrt(log(2 * 65536 / 0.01) / (2 * n)) + 2e-12


def local_phase_budget(reference, measured, shots):
    assert measured.keys() == reference.keys()
    worst = 0.0
    for label, rows in measured.items():
        assert len(rows) == 2 and all(sum(row) == shots for row in rows)
        z = complex(*[(bright - dark) / shots for _, bright, dark in rows])
        nominal = complex(*reference[label])
        half = error(shots, spread=2)
        assert abs(z.real - nominal.real) <= half
        assert abs(z.imag - nominal.imag) <= half
        demodulated = z * rect(1, -phase(nominal))
        worst = max(worst, abs(demodulated.imag) + sqrt(2) * half)
    # Each sharp incoming rung has three possible outgoing rung bins.
    # The balanced source averages the squared arm errors. The norm of
    # the signed port observable is 1, so its change is at most twice
    # the norm of the residual imaginary arm components.
    return 2 * sqrt(3) * worst


def same_counts(x, y, collapse_ports=False):
    nx, ny = x["accepted"], y["accepted"]
    tolerance = error(nx) + error(ny)
    for left, right in zip(x["joined_counts"], y["joined_counts"], strict=True):
        if collapse_ports:
            left, right = [sum(left)], [sum(right)]
        for a, b in zip(left, right, strict=True):
            assert abs(a / nx - b / ny) <= tolerance


def signed(record):
    return sum(x[1] - x[2] for x in record["joined_counts"]) / record["accepted"]


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    starts = data["enrollment_starts"]
    ready = data["battery_ready_rung"]
    for placement in data["placements"].values():
        for wait, panel in placement["holds"].items():
            for address in panel["work_bin_addresses"]:
                m, a, n, b = address
                initial = (m - (ready - a), n - (ready - b))
                assert initial in ((0, 1), (1, 0))
                assert (ready - a) + (ready - b) == m + n - 1
            results = []
            for station in panel["stations"]:
                records = station["compared"]
                phase_budget = local_phase_budget(
                    panel["posted_transition_reference"],
                    station["local_transition_calibration"],
                    data["calibration_starts"],
                )
                for record in records.values():
                    n = record["accepted"]
                    stopped = record["commissioning_counts"]
                    joined = record["joined_counts"]
                    assert len(joined) == len(panel["work_bin_addresses"])
                    assert all(len(row) == 3 and min(row) >= 0 for row in joined)
                    assert sum(stopped) == starts and sum(stopped[5:]) == n
                    assert sum(map(sum, joined)) == n
                native = records["native_matched"]
                n = native["accepted"]
                signed_error = error(n, spread=2)
                assert abs(signed(native)) <= signed_error
                for _, plus, minus in native["joined_counts"]:
                    assert abs(plus - minus) / n <= signed_error
                uncorrected = records["native_unmatched"]
                same_counts(native, uncorrected, collapse_ports=True)
                if wait != "0":
                    assert signed(uncorrected) > phase_budget + signed_error
                for direction, sign, port in (("plus", 1, 1), ("minus", -1, 2)):
                    a = records[f"installed_material_{direction}"]
                    b = records[f"matched_routing_tag_{direction}"]
                    same_counts(a, b)
                    same_counts(native, a, collapse_ports=True)
                    assert sign * signed(a) > 0.49 + error(a["accepted"], spread=2)
                    equal_turn = records[f"equal_turn_calibration_{direction}"]
                    assert (
                        sum(row[port] for row in equal_turn["joined_counts"])
                        == equal_turn["accepted"]
                    )
                pos = records["installed_material_plus"]
                results.append(
                    f"raw {signed(uncorrected):+.6f}, matched {signed(native):+.6f}, "
                    f"installed {signed(pos):+.6f}, "
                    f"count ±{signed_error:.6f}, reference ≤{phase_budget:.6f}"
                )
            print(
                f"{placement['offers']} offers, {wait} sweeps | " + " | ".join(results)
            )


if __name__ == "__main__":
    verify(json.loads((HERE / "records.json").read_text()))
