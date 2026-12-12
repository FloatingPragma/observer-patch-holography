"""Exhaust the single-owner binary maps and check nontrivial refinements."""

from itertools import product
import json
from math import log
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
api = runpy.run_path(str(HERE / "single.py"))
channel, read = api["channel"], api["read"]
BETA = log(1.5)


def test_binary_observers():
    # A real coherence of either pair alone is a possible tangent.
    # Compute the derivative of joint entropy directly from each table.
    for owner in range(3):
        passing = []
        for bits in product([0, 1], repeat=3):
            labels = dict(zip((-3, 0, 1), bits))

            def mask(z):
                return {labels[z[owner]]: 1}

            base = channel((0, 0), mask)
            residuals = []
            for source in ((0.02, 0), (0, 0.02)):
                other = channel(source, mask)
                residuals.append(-sum(
                    (other[key][i] - p) * log(p) / 0.02
                    for key, pair in base.items() for i, p in enumerate(pair) if p
                ))
            if max(map(abs, residuals)) < 1e-10:
                passing.append(bits)
        assert passing == [(0, 0, 1), (1, 1, 0)]


def test_refinements_and_erasure():
    # Keep a flank's colour flag but send an imperfect side report.
    def noisy_extra(z):
        flag = int(z[0] == 1)
        w = 0.75 if z[1] == 0 else 0.25
        return {(flag, 0): w, (flag, 1): 1 - w}

    def erased(z):
        return {0: 1}

    start, _, cost = read(channel((0, 0), noisy_extra))
    for rates in product((-0.15, 0.0, 0.15), repeat=2):
        p, _, changed = read(channel(rates, noisy_extra))
        assert cost - changed >= (p - start) * BETA - 1e-14
    pair = read(channel((-0.1, 0), erased))
    assert pair[0] > start and abs(pair[2]) < 1e-14


def test_work_and_reference():
    data = api["replay"]()
    assert data == json.loads((HERE / "single.json").read_text())
    reference = data["cases"]["ordinary"]["predictions"]
    assert reference["flank"]["even_odd_by_bit"] == [[0.3, 0.1], [0.3, 0.3]]
    assert reference["opposite"]["even_odd_by_bit"] == [[0.2, 0.2], [0.4, 0.2]]
    raw = json.loads((HERE.parents[1] / "readings.json").read_text())["rows"]
    for name, result in data["cases"].items():
        row = raw[name]
        for joint in row["joint"]:
            for meter in ("flank", "opposite"):
                rec = result["predictions"][meter]
                assert abs(sum(joint[3:]) - sum(r[1] for r in rec["even_odd_by_bit"])) < 1e-8
                assert rec["five_setting_loss"] >= BETA * (row["from_light"] - 52 - 5e-6)
                assert abs(rec["five_setting_entropy_gain"] - (row["entropy"] - raw["ordinary"]["entropy"])) < 1e-8


def test_parity_dependent_split_changes_the_slope():
    # Reveal an extra fair bit only on the active odd branch. Its
    # contribution to joint entropy is the branch probability times log 2.
    def split(z):
        return {int(z[0] == 1): 1}
    changes = []
    for direction in (-1, 1):
        records = channel((0.002 * direction, 0), split)
        p, h, c = read(records)
        e, o = records[1]
        refined = {0: records[0], 1: [e, o / 2], 2: [0, o / 2]}
        _, bulk, cost = read(refined)
        assert abs(bulk + cost - h - c - o * log(2)) < 1e-14
        changes.append((p, bulk + cost))
    slope = (changes[0][1] - changes[1][1]) / (changes[0][0] - changes[1][0])
    assert abs(slope - log(2)) < 1e-10
