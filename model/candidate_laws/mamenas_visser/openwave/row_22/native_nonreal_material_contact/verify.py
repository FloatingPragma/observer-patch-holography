"""Decode held work, emission, destination and signed contact counts."""

import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from ..protected_native_centre.verify import radius

HERE = Path(__file__).resolve().parent


def leaves(x):
    if isinstance(x, int):
        yield x
    else:
        for row in x:
            yield from leaves(row)


def decode(bank, accepted, categories, starts, held_words):
    assert len(bank["fills"]) == 2 and all(sum(f) == starts for f in bank["fills"])
    filled = [sum(f[5:]) for f in bank["fills"]]
    joined = min(filled)
    assert bank["unused"] == [n - joined for n in filled]
    held = bank["held_debits"]
    initial, terminal = held_words
    size = len(terminal)
    assert len(held) == len(initial) * size + 1
    assert sum(held) + bank["preparation_refusals"] == joined
    assert all(
        held[i * size + terminal.index(word)] == 0 for i, word in enumerate(initial)
    )
    assert abs(sum(held) / joined - 0.5) <= radius(joined)
    emission = bank["emission_delivery_counts"]
    assert len(emission) == len(categories) and sum(emission) == held[-1]
    assert accepted == [
        i for i, q in enumerate(categories) if q[1:3] == [1, 2] and q[4] is True
    ]
    assert abs(sum(emission[k] for k in accepted) / held[-1] - 0.25) <= radius(held[-1])
    from_delivery = bank["contact_by_delivery_category"]
    assert len(from_delivery) == len(accepted)
    for j, pack in zip(accepted, from_delivery, strict=True):
        assert len(pack) == 4
        assert all(sum(leaves(q)) == emission[j] for q in pack)
    return sum(emission[j] for j in accepted)


def pair(bank, q, limb, sign=0, ret=7):
    joined = bank["contact_by_delivery_category"]
    return [sum(t[q][side][limb][sign][ret] for t in joined) for side in range(2)]


def signed(bank, q, limb, sign=0):
    bright, dark = pair(bank, q, limb, sign)
    return (bright - dark) / (bright + dark), radius(bright + dark, span=2)


def compare_work(r, b, nr, nb):
    marked, blank = r["contact_by_delivery_category"], b["contact_by_delivery_category"]
    error = radius(nr) + radius(nb)
    for q in range(4):
        for limb in range(2):
            for sign in range(4):
                for term in range(8):

                    def marginal(data):
                        return sum(
                            bank[q][side][limb][sign][term]
                            for bank in data
                            for side in range(2)
                        )

                    assert abs(marginal(marked) / nr - marginal(blank) / nb) <= error


def verify(data):
    assert (
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == data["protocol_sha256"]
    )
    assert data["zero_turn_appointment"][3] == 0
    assert data["return_bits"][-1] == [True, True, True] and data["signs"][0] == [1, 1]
    words = data["held_initial_words"], data["held_terminal_words"]
    for key, calibration in data["independent_probe_reads"].items():
        assert calibration["counts_upper_lower_axial"] == (
            [2**22, 0, 0] if key.startswith("1/") else [0, 2**22, 0]
        )
        assert all(
            x["interval"][0] <= data["rung_gap"] <= x["interval"][1]
            for x in calibration["four_work_clock_calibrations"]
        )
    for offers, setting in data["placements"].items():
        stats = {}
        for name, arm in setting["arms"].items():
            summaries = []
            for station in arm["stations"]:
                valid = {
                    tag: decode(
                        bank,
                        arm["admitted_indices"],
                        arm["delivery_categories"],
                        data["starts_per_fill"],
                        words,
                    )
                    for tag, bank in station.items()
                }
                native = station["native"]
                for limb in range(2):
                    for k in range(4):
                        real, imag = arm["contact_forecast"][limb][k]
                        denominator = real * real + imag * imag + 0.25
                        for q, quadrature in enumerate((real, imag)):
                            observed, allowance = signed(native, q, limb, k)
                            assert abs(observed - quadrature / denominator) <= allowance
                        if name.startswith("marked") or name in (
                            "clear_cut",
                            "clear_orthogonal",
                        ):
                            observed_y, e = signed(native, 1, limb, k)
                            assert abs(observed_y) <= e and e < sqrt(3) / 2
                    for route, orientation in (
                        ("route_positive", 1),
                        ("route_negative", -1),
                    ):
                        y, e = signed(station[route], 1, limb)
                        assert abs(y - orientation * sqrt(3) / 2) <= e
                        assert (
                            pair(station[route], 2 if orientation == 1 else 3, limb)[1]
                            == 0
                        )
                for route in ("route_positive", "route_negative"):
                    compare_work(
                        station[route],
                        station["route_parked"],
                        valid[route],
                        valid["route_parked"],
                    )
                y, e = signed(native, 1, 1)
                summaries.append((y, e))
            stats[name] = summaries
            print(
                f"{offers} offers, {name}: "
                + " / ".join(f"{y:+.6f} ± {e:.6f}" for y, e in summaries)
            )
        for i, (upper, error) in enumerate(stats["clear_upper"]):
            assert abs(upper) > error
            for opposite in ("clear_conjugate", "clear_reverse_order"):
                rev, width = stats[opposite][i]
                assert upper * rev < 0 and abs(upper + rev) <= error + width


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
