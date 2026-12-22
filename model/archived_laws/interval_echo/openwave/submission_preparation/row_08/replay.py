"""Test the blank contact's possible load changes and reduce the collective-wall counts."""

from fractions import Fraction
from itertools import product
import json
from math import isclose
from pathlib import Path


def main():
    record = json.loads(Path(__file__).with_name("wall_counts.json").read_bytes())
    # The free contact contains a swap plus terms diagonal in these load words.
    # A nonzero commutator with a number counter therefore needs a swap that
    # connects words with different counts for that counter.
    words = list(product(range(3), repeat=2))
    for material in range(3):
        assert all(w.count(material) == w[::-1].count(material) for w in words)
    assert record["free_blank_histogram_commutators"] == [0, 0, 0]
    assert (2, 0)[::-1] != (1, 1)
    assert sum((2, 0)) == sum((1, 1)) and (2, 0).count(1) != (1, 1).count(1)
    assert (
        record["free_20_to_11_matrix_element"],
        record["planted_20_to_11_matrix_element"],
    ) == ("0", "1")
    a, b, c = (
        record[k] for k in ("one_material_mode_each", "ordered_ring", "wall_launches")
    )
    assert 0 < a <= b < c
    assert isclose(float(Fraction(a, c)), record["all_launch_probability"])
    assert isclose(float(Fraction(a, b)), record["conditional_on_ordered"])
    print(
        f"{a:,} one-per-wing material records in {c:,} simulated launches "
        f"({a / c:.5%}); {a / b:.5%} among {b:,} ordered-ring records."
    )
    print(
        f"Measured daughter guide gap {record['native_guide_gap']:.4f} material units."
    )


if __name__ == "__main__":
    main()
