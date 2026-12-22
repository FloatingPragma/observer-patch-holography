"""Read the archived observer counts and recompute the finite predictions, offline."""

import cmath
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def contains(interval, expected):
    assert interval[0] - 1e-11 <= expected <= interval[1] + 1e-11, (interval, expected)


def decay(bank, name, total):
    first = bank["first_positive_output_time_zero_is_none"]
    terminal = bank["end_source_level_by_number_of_positive_receiver_reads"]
    assert sum(first) == sum(map(sum, terminal)) == total
    prior = None
    count_reads = 0
    for stop, bins in enumerate(
        bank["per_offer_incoming_source_receiver_outgoing_sign_source_receiver"], 1
    ):
        incoming = [[0, 0], [0, 0]]
        outgoing = [[0, 0], [0, 0]]
        for i in range(2):
            for j in range(2):
                for sign in range(2):
                    for a in range(2):
                        for b in range(2):
                            n = bins[i][j][sign][a][b]
                            assert n >= 0
                            assert not n or i + j == a + b
                            assert not n or i != j or sign == 0
                            assert not n or name != "ordinary" or (a, b) == (i, j)
                            incoming[i][j] += n
                            outgoing[a][b] += n
        if prior is None:
            assert incoming[int(name != "cold")][0] == total
        elif name == "reuse":
            assert incoming == prior
        else:
            assert incoming == [[sum(row), 0] for row in prior]
        assert sum(map(sum, outgoing)) == total
        count_reads += outgoing[0][1] + outgoing[1][1]
        prior = outgoing
        expected = 2.0**-stop if name in ("registered", "reuse") else 1
        contains(bank["no_first_positive_output_by_offer_99"][stop - 1], expected)
    assert [sum(row) for row in terminal] == [sum(row) for row in prior]
    assert sum(k * n for row in terminal for k, n in enumerate(row)) == count_reads
    expected_terminal = {
        "registered": 2.0**-12,
        "ordinary": 1,
        "reuse": 0.5,
        "cold": 0,
    }[name]
    contains(bank["terminal_hot_fraction_99"], expected_terminal)
    if name == "registered":
        assert first[0] == terminal[1][0]
        assert sum(first[1:]) == terminal[0][1]
    elif name == "reuse":
        assert sum(sum(row[2:]) for row in terminal) > 0
    else:
        assert first[0] == total


def mechanical(row, arm, sector, total):
    charge = 1 - 2 * sector if arm == "opposite_standard" else 0
    for polarity, offsets in row["raw"].items():
        kick = int(polarity) * 3 * charge
        for offset, out in offsets.items():
            n = sum(out["counts"])
            if arm == "opposite_standard":
                assert n == total == out["commissioned_standard_starts"]
            else:
                assert n == sum(out["first_release_times"])
                assert total == out["no_release_by_twelve"] + n
            initial = int(offset)
            expected = (initial + kick) ** 2 if initial else kick
            assert out["counts"][out["outcomes"].index(expected)] == n
            contains(out["mean_99"], expected)
    for meter in ("momentum", "work"):
        contains(row[meter + "_unit_99"], charge)
        assert max(abs(a - charge) for a in row[meter + "_unit_99"]) < 0.00004


def phase(panel, route, stops, total):
    lookup = {port: index for index, port in enumerate(route)}
    for word, data in panel.items():
        control = word == "whole_exchange_control"
        contacts = [
            (lookup[a], lookup[b]) for a, b in data["physical_receiving_contacts"]
        ]
        # Exact rational amplitudes before the final complex Fourier analyzer.
        v = [Fraction(1)] + [Fraction(0)] * (len(route) - 1)
        for t in range(max(stops) + 1):
            if t in stops:
                for wind, readings in data["mode_contrasts"].items():
                    factors = [
                        cmath.exp(-2j * math.pi * int(wind) * j / len(route))
                        for j in range(len(route))
                    ]
                    amplitude = sum(x * y for x, y in zip(factors, v)) / math.sqrt(
                        len(route)
                    )
                    if control:
                        assert abs(abs(amplitude) - 1 / math.sqrt(len(route))) < 1e-12
                    for tag, predicted in (
                        ("X", amplitude.real),
                        ("Y", amplitude.imag),
                    ):
                        out = readings[stops.index(t)][tag]
                        assert abs(out["exact_contrast"] - predicted) < 1e-11
                        missing, pp, pm, mp, mm = out[
                            "no_release_plus_read_pair_minus_read_pair"
                        ]
                        assert missing + pp + pm + mp + mm == total
                        measured = 2 * (pp + mm) / (total - missing) - 1
                        contains(out["conditional_contrast_99"], measured)
                        contains(out["conditional_contrast_99"], predicted)
            for a, b in contacts:
                if control:
                    v[a], v[b] = v[b], v[a]
                else:
                    v[a] = v[b] = (v[a] + v[b]) / 2
            assert sum(v) == 1


def check(receipt):
    assert receipt["schema"] == "oph.mv.ow09.physical-decay.v1"
    assert (
        receipt["grade"] == "Partial" and receipt["full_submission_clearance"] is False
    )
    assert receipt["branch_reduction"]["oriented_seams"] == 60
    assert receipt["branch_reduction"]["tested_sectors"] == 2
    for source in receipt["source"].values():
        assert source["per_booking_emission"] == 0.5 and source["positive_gap"] > 0
        assert max(source["splitter_signed_path_residuals"]) < 1e-11
    for lab in receipt["labs"].values():
        for sector, data in lab["sectors"].items():
            for name, bank in data["open_and_controls"].items():
                decay(bank, name, receipt["path_starts"])
            assert (
                sum(data["independent_two_hot_positive_outputs"])
                == receipt["path_starts"]
            )
            assert data["independent_two_hot_positive_outputs"][2] > 0
            for arm, row in data["mechanical"].items():
                mechanical(row, arm, int(sector), receipt["charge_starts"])
        phase(
            lab["phase"],
            receipt["receiving_route"],
            receipt["phase_stops"],
            receipt["phase_starts"],
        )


if __name__ == "__main__":
    data = (HERE / "results.json").read_bytes()
    check(json.loads(data))
    print("Verified decay counts, both calibrated charge readouts and 288 phase banks.")
    print("results.json SHA-256", sha256(data).hexdigest())
