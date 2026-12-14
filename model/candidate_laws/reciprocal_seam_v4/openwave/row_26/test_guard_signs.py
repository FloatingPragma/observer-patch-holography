"""A sign-only check of the inherited six-owner instrument before release."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


RECEIPT = (
    Path(__file__).resolve().parents[3]
    / "reciprocal_seam/openwave/row_26/rim_capacity/receipt.json"
)
SHA = "beb6c37592b5415bc0687dc60079a8c80e4dd9734bb059f1d7fe7e261754c628"


def test_opening_slopes():
    data = RECEIPT.read_bytes()
    assert sha256(data).hexdigest() == SHA
    original = json.loads(data)
    rows = original["conditional_words"]
    assert len(rows) == 12 and sum(row["ordinary_weight"] for row in rows) == 132
    resident = original["resident_guard_bond_energy"]
    all_bonds = resident["guard_bonds"]
    inside = set(original["owners"])
    signs = []
    powers = []
    internal = []
    like = []
    for row, material in zip(rows, resident["readings"], strict=True):
        assert material["opening"] == row["opening"]
        guards = {
            owner: row["opening"][i]
            for i, owner in enumerate(original["owners"])
            if i in [3, 5]
        }
        # Overlap with the original after a booked swap is 1 for equal
        # sharp labels, 0 for different loads or different sharp labels.
        # A uniform guard single agrees with any neutral single with prob 1/5.
        odd = [(1 - (Q(1, 5) if guards[g] == 1 else 0)) / Q(2) for g, _ in all_bonds]
        assert len(odd) == 6
        signs.append(sum(odd))
        internal.append(
            sum(p for p, (_, j) in zip(odd, all_bonds, strict=True) if j in inside)
        )
        d = row["distinct_full_completions"]
        assert d == row["ordinary_weight"]
        powers.append([1, 5, 25].index(d))
        like.append(row["signs"][0] == row["signs"][1])
    for i in range(1, 12):
        assert powers[i] - powers[0] == -Q(10, 3) * (signs[i] - signs[0])
    assert len(set(zip(powers, internal, strict=True))) > len(set(powers))

    def at_agreement(x):
        return sum(
            p * r["ordinary_weight"] * (x / 72 if same else (1 - x) / 60)
            for p, r, same in zip(signs, rows, like, strict=True)
        )

    assert at_agreement(Q(25, 44)) - at_agreement(Q(6, 11)) == Q(1, 880)
