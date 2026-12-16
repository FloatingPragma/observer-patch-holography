"""Test the proposed edge multiplicities against independent price probabilities."""

from fractions import Fraction
from math import log
import json
import numpy as np

from . import edge_counts as e
from .crossing_bit import launch_directions
from ..row_27 import guide_scale


def test_integer_scope():
    r = e.receipt()
    assert r == json.loads(e.OUT.read_text())
    assert (
        len(list(e.dimensions(r["A"]))) == 189
        and len(list(e.dimensions(r["B"]))) == 160
    )
    assert all(7 * d[0] * d[2] ** 3 != 27 * d[1] ** 3 for d in e.dimensions(r["A"]))
    assert r["equal_weights"] == [[r["A"], [5, 4, 1]], [r["A"], r["B"]]]


def test_actual_slopes_with_both_hidden_controls():
    v, u = e.region.directions()
    directions = launch_directions()
    columns = np.stack((directions["F"], directions["R"], v, u))

    def response(cut, d):
        gate, links = e.region.STOPS[cut]
        p = e.region.nb.pull(gate, e.region.count_effects(links))
        m = p.trace(axis1=1, axis2=2).real
        return np.log(np.array(d) / m) @ np.einsum("aij,bji->ab", p, columns).real

    a = response(1, [7, 3, 1, 1])
    for db in [*e.dimensions([10, 8, 2], True), (3, 3, 1)]:
        b = response(0, db)
        # Normalize to unit B weight. Choose A weight by the hidden V change only.
        weight = -b[2] / a[2]
        if weight < 1e-10:
            continue
        f, r, s, t = b + weight * a
        assert f > 0 and abs(s) + abs(t) < 1e-10
        assert (r / f > 0.5) == (db == (3, 3, 1))
        if db == (3, 3, 1):
            assert abs(weight - log(16 / 15) / log(3)) < 1e-12
        else:
            assert r / f < 13 / 64


def test_all_eighteen_transported_rulers():
    """Use each holder's own field Gram matrix, without equating step lengths."""
    entries = json.loads(guide_scale.OUT.read_bytes())["entries"]
    assert set(entries) == {"1235", "1544", "21352"}
    limits = []
    for panel in entries.values():
        taps = {(i, j): np.array(row).reshape(3, 3) for i, j, *row in panel["taps"]}
        counts, frames, _ = guide_scale.recover(panel["owners"], taps)
        for axes, gram in zip(frames, panel["self_numerators"], strict=True):
            # Only sites 2 through 5 change. The common Gram denominator cancels.
            x = counts[1:5, axes].astype(object)
            diff = x[:, None, :] - x[None, :, :]
            d = ((diff @ np.array(gram, dtype=object)) * diff).sum(axis=2)
            t = d.max()
            assert 0 < 2 * max(d[0, 1], d[2, 3]) <= t
            for row in d:
                # At squared radius t+s both sums increase by 2s.
                # The ratio thus stays between the boundary value and 1.
                outer = 2 * t - row[0] - row[3]
                inner = 2 * t - row[1] - row[2]
                assert t <= 2 * min(outer, inner) <= 2 * max(outer, inner) <= 4 * t
                limits.append(Fraction(1, 2) + Fraction(outer, 2 * inner))
    assert len(limits) == 18 * 4
    assert (min(limits), max(limits)) == (Fraction(5, 7), Fraction(13, 10))


def test_no_integer_choice_in_the_wider_interval():
    # For radius squared t strictly enclosing every pair, D23,D45 <= t/2
    # put each two-site sum in (t/2,2t]. Hence 5/8 < R/F < 5/2.
    # R/F = (16 L/K - 19)/64 requires 59 K < 16 L < 179 K.
    for db in e.dimensions([10, 8, 2]):
        x, y, z = e.factor([10, 8, 2], db, 1)
        k = x * z / y**2
        if k > 1:
            assert (y / x) ** 16 < k**59 or (y / x) ** 16 > k**179
