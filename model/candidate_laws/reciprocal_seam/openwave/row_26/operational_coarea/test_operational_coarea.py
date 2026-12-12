"""Check both the binary measurement and the failure of a spatial interpretation."""

from fractions import Fraction as Q
from itertools import product
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea import (
    measure as m,
    translations as tr,
)


def test_terminal_comparisons_and_control():
    # The detector includes two endpoint labels even for equal charges.
    for x, y, f in product(range(7), range(7), (-3, 0, 3)):
        assert m.change(x, y, f, "stock") == int(x != y)
        differs = int(m.CHARGE[x] != m.CHARGE[y])
        for mode in ("charge_only", "charge_gated"):
            assert m.change(x, y, f, mode) == differs
    assert m.change(6, 5, 0, "stock") == 1
    assert m.change(6, 5, 0, "charge_gated") == 0
    assert m.change(6, 0, 0, "charge_gated") == 1
    for x, y in product(range(2), repeat=2):
        assert m.parity(x, y) == x * y


def test_blind_pulses_agree_with_five_contact_herald():
    # Determine feasibility through the repair, including the second birth.
    for w in m.opening_words():
        resolved = [m.change(w[0], w[i], 0, "stock") for i in (3, 5)]
        both = m.parity(*resolved)
        altered = (w[1], w[0], *w[2:])
        possible = obstructions(altered)
        assert both == int(possible == (2, 4))


def obstructions(word):
    strict = []
    for i, (a, b) in enumerate(m.SLOTS):
        terms = m.ob.repair_terms(word[a], word[b])
        if any(t.collar is not None for t in terms):
            strict.append(i)
        # If a guard fires, the required herald pattern has failed.
        if strict and strict[-1] not in (2, 4):
            break
        word = list(word)
        word[a], word[b] = terms[0].left, terms[0].right
    return tuple(strict)


def test_central_and_translated_observers():
    records = m.report(json.loads((m.HERE / "contacts.json").read_bytes()))
    saved = json.loads((m.HERE / "readings.json").read_bytes())
    assert json.loads(json.dumps(records, default=str)) == saved
    central = records["centers"][m.HOME]["r2"]
    assert central["histories_by_charge_count"] == {1: 256, 2: 400}
    assert central["delta"]["S"] == {2: Q(1, 2)}
    assert central["delta"]["A"] == central["delta"]["layer"] == -Q(1, 2)
    assert central["delta"]["V"] == central["delta"]["singles"] == 0
    assert central["absolute_layer_matches"] == 60
    assert (central["equal_volume_pairs"], central["unequal_gradients"]) == (1971, 0)
    assert sorted(a["V"] for a in central["arms"]["1"]) == [0, 1, 4, 5]
    assert sorted(a["V"] for a in central["arms"]["-1"]) == [0, 1, 3, 6]
    for control in records["controls"].values():
        assert control["delta"]["A"] == 0
        assert control["mean"]["A"] == Q(16, 33)
    shifted = records["centers"][m.LEFT]["outward"]
    assert shifted["mask_weight"] == Q(3, 11)
    assert shifted["S_at_V"] == {2: Q(96, 121)}
    assert shifted["residual_bits"] == {2: Q(439, 484)}


def test_all_real_directions():
    cert = tr.certify(tr.ensemble(json.loads((m.HERE / "outer.json").read_bytes())))
    assert json.loads(json.dumps(cert, default=str)) == json.loads(
        (m.HERE / "certificate.json").read_bytes()
    )
    assert cert["centers"] == 87 and len(cert["volume_basis"]) == 10
    fixed = cert["fixed_masks"]
    assert fixed["area_in_volume_span"] == 253
    assert len(fixed["zero_entropy"]) == 6
    assert len(fixed["same_entropy"]) == 2
    assert fixed["two_radii_outside_span"] == 0
    for direction in cert["corrected"].values():
        assert direction["conclusion"]["panels"] == 94


def test_changed_comparison_can_fail():
    rows = {"volume": [1, 1], "sum": [1, 1]}
    space = tr.Span(rows)
    assert space.dual([2, 2]) == {"volume": "2"}
    assert space.dual([2, 3]) is None
    panels = {
        (0, 1): ({0: {}, 1: {}}, {0: {"A": 0}, 1: {"A": 0}}),
        (1, 1): ({0: {3: 1}, 1: {}}, {0: {"A": 0}, 1: {"A": 1}}),
    }
    with pytest.raises(ValueError, match="Unconstrained calibrated area"):
        tr.all_zero([0, 1], panels, space, panels.keys(), (0, 1))
