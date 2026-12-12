from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

import pytest

from .pair_gap import audit

WORDS = json.loads(Path(__file__).with_name("words.json").read_text(encoding="utf-8"))


def test_native_release_resolves_every_pair_input():
    measured = audit(WORDS, 1)
    assert measured["separation_ranks_through_order_two"] == [2, 4, 6]
    assert measured["detector_determinant"] == "-625/665856"
    assert measured["permanently_adjacent_dimension"] == 0
    fixed = measured["fixed_exposure"]
    assert fixed["intact_separation_interval"] == [6283238273,6283238274]
    assert fixed["copied_separation_interval"] == [8741105337,8741105338]
    assert sorted(c["birth_branch"] for c in WORDS["side_controls"]) == list(range(4))
    assert all([c["ordinary"], c["transferred"], c["returned"]] == [False, True, False]
               for c in WORDS["side_controls"])
    dwell = measured["unit_mean_exponential_exposure"]
    assert dwell["minimum_probability_above_1_in_50000"]
    assert Fraction(8536,10**6) < Fraction(dwell["intact_separation_probability"]) < Fraction(8537,10**6)
    assert Fraction(7629,10**6) < Fraction(dwell["copied_separation_probability"]) < Fraction(7630,10**6)
    first = list(map(Fraction, measured["source_separation_taylor_through_order_four"]))
    copied = list(map(Fraction, measured["copied_charge_separation_taylor_through_order_four"]))
    assert first[:4] == copied[:4] == [0, 0, Fraction(1,4), 0]
    assert first[4] - copied[4] == Fraction(3239,19584)


def test_dark_modes_at_field_off_and_controlled_alterations():
    control = audit(WORDS, 0)
    assert control["permanently_adjacent_dimension"] == 2
    assert control["unit_mean_exponential_exposure"] == {
        "minimum_probability_above_1_in_50000":False,
        "intact_separation_probability":"2/237", "copied_separation_probability":"538/71337"}
    for field in ("swap", "quiet"):
        changed = deepcopy(WORDS)
        changed["words"][0]["services"][0][field]["signed_halves"] = -2
        with pytest.raises(ValueError):
            audit(changed, 1)
    changed = deepcopy(WORDS)
    changed["words"][0]["word"]["field"][0] = "-13/17"
    with pytest.raises(ValueError):
        audit(changed, 1)
