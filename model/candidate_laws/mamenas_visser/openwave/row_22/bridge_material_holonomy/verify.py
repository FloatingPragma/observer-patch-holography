"""Decode both bridge battery words and the retained source phases independently."""

import gzip
from hashlib import sha256
import json
from math import atan2, pi, sqrt
from pathlib import Path

from ..native_nonreal_material_contact.verify import leaves
from ..protected_native_centre.verify import radius
from ..work_compatible_centre.verify import phase_interval

HERE = Path(__file__).resolve().parent


def sector_rungs(lines, sector):
    return sum(x % 3 for x in lines if x // 3 == sector)


def complete(bank, data, selected):
    fills = bank["fills"]
    assert len(fills) == 2 and all(sum(f) == data["starts_per_fill"] for f in fills)
    slots = [sum(f[5:]) for f in fills]
    n = min(slots)
    assert bank["unused"] == [x - n for x in slots]
    held = bank["held_work"]
    assert sum(held) + bank["refused"] == n
    terminal = data["held_terminal_words"]
    assert len(held) == 2 * len(terminal) + 1
    for i, j in enumerate(data["held_input_words"]):
        assert held[i * len(terminal) + terminal.index(j)] == 0
    paired = list(leaves(bank["paired_source_delivery_counts"]))
    assert sum(paired) == held[-1]
    taken = sum(paired[k] for k in selected)
    assert abs(taken / held[-1] - 1 / 16) <= radius(held[-1])
    assert all(sum(leaves(q)) == taken for q in bank["terminal"])
    return taken


def work_valid(a, b, states, inputs, ready):
    for n, (lu, lv) in enumerate(zip(a, b, strict=True)):
        for k, (x, y) in enumerate(zip(lu, lv, strict=True)):
            if x + y:
                for sector, record, beg in zip(
                    (1, 0), states[k][3:], ready, strict=True
                ):
                    assert beg - record == sector_rungs(
                        states[k][:3], sector
                    ) - sector_rungs(inputs[n], sector)


def protected_returns(bank, limb, outcome):
    return [
        [row[side][limb][0][outcome] for side in range(2)] for row in bank["terminal"]
    ]


def verify(data):
    assert (
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == data["protocol_sha256"]
    )
    ready = data["bridge_ready_levels"]
    assert data["signed_words"][0] == [1, 1, 1]
    for key, placement in data["placements"].items():
        for name, bench in placement["test"].items():
            marks = bench["states"]
            origins = bench["inputs"]
            assert all(
                marks[k] == start + ready
                for k, start in zip(bench["return_indices"], origins, strict=True)
            )
            lanes = bench["source_labels"]
            good = [
                i * len(lanes[1]) + j
                for i, a in enumerate(lanes[0])
                for j, b in enumerate(lanes[1])
                if a[-1] is True and b[-1] is True
            ]
            assert good == bench["accepted_pair_bins"]
            for station in bench["stations"]:
                for clock, target in zip(
                    station["fresh_clocks"],
                    data["clock_calibration_radians"],
                    strict=True,
                ):
                    assert clock["interval"][0] <= target <= clock["interval"][1]
                forms = station["arms"]
                size = {
                    label: complete(ctrl, data, good) for label, ctrl in forms.items()
                }
                work = forms["work"]["terminal"][0]
                echo = forms["echo"]
                phantom = forms["address_root"]
                paid = []
                for meter in (3, 4):
                    paid.append(
                        sum(
                            val
                            for limb in work
                            for word in limb
                            for record, val in zip(marks, word, strict=True)
                            if record[meter] != ready[meter - 3]
                        )
                        / size["work"]
                    )
                for word_a, word_b in zip(*[z for z in work], strict=True):
                    work_valid(
                        [word_a, word_b], [word_a, word_b], marks, origins, ready
                    )
                for q in phantom["terminal"]:
                    for limb, mark in enumerate(work):
                        for i, word in enumerate(mark):
                            for k, count in enumerate(word):
                                always = q[0][limb][i][k] + q[1][limb][i][k]
                                assert abs(
                                    always / size["address_root"] - count / size["work"]
                                ) <= radius(size["address_root"]) + radius(size["work"])
                ranges = []
                for limb, k in enumerate(bench["return_indices"]):
                    exact = complex(*bench["return_amplitudes"][limb][0])
                    data_lamps = protected_returns(echo, limb, k)
                    target_lamps = protected_returns(phantom, limb, k)
                    lo, hi = phase_interval(data_lamps)
                    ranges.append((lo, hi))
                    assert lo <= atan2(exact.imag, exact.real) <= hi
                    assert all(not lo <= z <= hi for z in (-2 * pi / 3, 2 * pi / 3))
                    assert target_lamps[2][1] == 0
                    c, d = target_lamps[1]
                    assert abs((c - d) / (c + d) - sqrt(3) / 2) <= radius(c + d, span=2)
                    # Also verify signed scale against the stationary real
                    # reference, independent of the angular read.
                    b = 1 / sqrt(8)
                    for q, v in enumerate((exact.real, exact.imag)):
                        plus, minus = data_lamps[q]
                        assert abs(
                            (plus - minus) / (plus + minus)
                            - 2 * b * v / (abs(exact) ** 2 + b * b)
                        ) <= radius(plus + minus, span=2)
                if name == "marked_upper" and key == "3":
                    assert ranges[0][1] < ranges[1][0]
                if "paid_marker_polarimeter" in forms:
                    polar = forms["paid_marker_polarimeter"]["terminal"][0]
                    for i, panel in enumerate(polar):
                        origin = sector_rungs(origins[i], 1)
                        selected = [
                            k
                            for k, state in enumerate(marks)
                            if state[3] == ready[0]
                            and state[0] // 3 == 1
                            and state[0] % 3 == origin
                        ]
                        for row in panel:
                            tally = [sum(row[k][j] for k in selected) for j in range(3)]
                            assert sum(tally) > 0
                            law = data["marker_input_polarization"][origin]
                            assert all(
                                abs(c / sum(tally) - p) <= radius(sum(tally))
                                for c, p in zip(tally, law, strict=True)
                            )
                print(
                    f"{key} offers {name}: phases {ranges}, nonzero bridge work {paid}"
                )


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
