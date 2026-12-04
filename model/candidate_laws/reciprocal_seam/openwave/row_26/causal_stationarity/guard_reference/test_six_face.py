"""Verify the guard census by a static matching calculation on uncompressed stocks."""

from collections import Counter
from copy import deepcopy
from fractions import Fraction
from itertools import combinations, product
import json
import sys

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference import six_face
from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.six_face import (
    RECEIPT, replay,
)


def test_verifier_rejects_retyped_preparation_count(tmp_path, monkeypatch):
    record = json.loads(RECEIPT.read_bytes())
    record["opening_load_words"] = float(record["opening_load_words"])
    changed = tmp_path / "six-face.json"
    changed.write_text(json.dumps(record), encoding="utf-8")
    monkeypatch.setattr(six_face, "RECEIPT", changed)
    monkeypatch.setattr(sys, "argv", ["six_face", "--verify"])
    with pytest.raises(ValueError, match="differs from receipt"):
        six_face.main()


def test_full_sharp_inventory_by_disjoint_initial_contrasts():
    record = json.loads(RECEIPT.read_bytes())
    # A strict service consumes its two extreme loads and cannot create an extreme
    # elsewhere. The surviving initial contrasts consequently form a greedy matching.
    endpoints = [(i, (i+1) % 6) for i in range(6)]
    for arm in ("native", "reverse_order"):
        counts = Counter()
        histogram = Counter()
        order = record[arm]["edge_order"]
        for word in product(range(7), repeat=6):
            eligible = {i: (1 if word[l] == 6 else -1) for i, (l, r) in enumerate(endpoints)
                        if {word[l], word[r]} == {0, 6}}
            used = set()
            measured = {}
            for i in order:
                if i in eligible and used.isdisjoint(endpoints[i]):
                    used.update(endpoints[i])
                    measured[i] = eligible[i]
            histogram[len(measured)] += 1
            for a, b in combinations(sorted(measured), 2):
                counts[a, b, measured[a], measured[b]] += 1
        assert [histogram[i] for i in range(4)] == record[arm]["birth_counts_zero_through_three"]
        for row in record[arm]["pairs"]:
            a, b = row["edges"]
            n = [counts[a, b, x, y] for x, y in product((1, -1), repeat=2)]
            assert n == row["admitted_weights"]
            assert Fraction(row["joint_guard_probability"]) == Fraction(sum(n), 7**6)
            assert Fraction(row["pair_absent_probability"]) == 1-Fraction(sum(n), 7**6)


def test_four_crossing_record_and_heralds():
    record = json.loads(RECEIPT.read_bytes())
    assert replay(record["source"]) == record
    experiment = record["regional_comparison"]
    arms = experiment["example_both_coins_zero_and_left_weak_upper"]
    for arm, initial in (("plus_minus", 0), ("minus_plus", -6)):
        r = arms[arm]
        assert Fraction(r["branch_weight"]) == Fraction(1, 16)
        assert sum(map(Fraction, r["opening"]["four_outward_crossings"])) == initial
        for cut in ("closing", "after_face_step"):
            assert sum(map(Fraction, r[cut]["four_outward_crossings"])) == -3
            assert r[cut]["region_stock_thirds"] == -3
        assert Fraction(r["magnetic_from_changes"]) == -1
    assert [r["changed_law_joint_birth_probability"] for r in experiment["pre_sweep_exchanges"]] == [
        "1/8", "1/4", "1/4", "1/8"]
    assert [r["actual_birth_edges"] for r in experiment["pre_sweep_exchanges"]] == [
        [2], [1, 3], [1, 3], [2]]


def test_projection_rejects_relabelled_endpoint():
    row = deepcopy(json.loads(RECEIPT.read_bytes())["source"])
    row["rim_then_exterior"][1]["slots"][1] ^= 1
    with pytest.raises(ValueError, match="gateway projection"):
        replay(row)
