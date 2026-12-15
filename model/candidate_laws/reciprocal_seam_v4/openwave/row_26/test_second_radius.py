"""Two survey radii, a held launch and a second profile inside the same hull."""

from flint import arb, arb_mat, ctx
import numpy as np

from . import moving_source as m, survey_kernel as s


def test_profile_and_rims():
    names, ids, grid, err = m.survey()
    with ctx.workprec(160):
        a, b = (((1 + sign / arb(5).sqrt()) / 2).sqrt() for sign in (1, -1))

        def position(j):
            x, z, y, w = [
                arb(int(v), int(e)) / (2 * m.slab.S)
                for v, e in zip(grid[j], err, strict=True)
            ]
            return a * x, b * y + a * w, b * z

        def sq(v):
            return v * v  # Intervals may straddle zero.

        def dist2(j):
            return sum(
                sq(u - v) for u, v in zip(position(j), position(ids[2]), strict=True)
            )

        # The two unit bridges have exact length one, checked in folded_guide.
        inner, outer = [dist2(np.searchsorted(names, j)).sqrt() for j in (5054, 384)]
        assert arb(".2824186") < inner < arb(".2824187")
        assert arb("1.0186958") < outer < arb("1.0186960")
        for j, name in enumerate(names):
            if name in (290, 291, 481, 5054, 384):
                continue
            d = dist2(j)
            assert d > inner**2 and (d < 1 or d > outer**2)

        lo, hi, beta, _ = s.calibration()
        tilt = arb(3) / 20
        low = arb("-.316")
        high = lo * hi / (low * (1 + tilt**2))
        assert arb(".0623833") < high < arb(".0623834")
        # A convex combination of the holder and a known triangle for every tip.
        for k, j in enumerate(ids):
            centre = position(j)
            for z, tri in [(low, m.BOTTOM[int(1 <= k <= 3)]), (high, m.TOP)]:
                vertices = [position(np.searchsorted(names, w)) for w in tri]
                mat = arb_mat([[v[d] - centre[d] for v in vertices] for d in range(3)])
                delta = arb_mat([[-b * tilt * z], [a * tilt * z], [z]])
                weights = mat.solve(delta).entries()
                assert min(weights) > 0 and sum(weights) < 1

        def slopes(c, r, lower, upper, t):
            # Entropy slopes per moving contrast, score increment 1/2.
            out = []
            for j in ids:
                x, y, _ = [
                    v - u for v, u in zip(position(j), position(ids[c]), strict=True)
                ]
                h = arb(0)
                for z, p in [
                    (lower, upper / (upper - lower)),
                    (upper, -lower / (upper - lower)),
                ]:
                    w = r**2 - sq(x - b * t * z) - sq(y + a * t * z) - z**2
                    assert w > 0 or w < 0
                    if w > 0:
                        h += p * w
                out.append(h * arb.pi() ** 2 / (16 * r))
            return out

        normal, tilted = (lo, hi, 0), (low, high, tilt)
        for profile in (normal, tilted):
            for c in [2, 3]:
                unit = slopes(c, arb(1), *profile)
                assert abs(unit[c] - beta / 2) < arb("1e-7")
                assert all(v.is_zero() for j, v in enumerate(unit) if j != c)
        near = [slopes(2, inner, *p) for p in (normal, tilted)]
        assert all(v.is_zero() for row in near for j, v in enumerate(row) if j != 2)
        assert near[0][2] - near[1][2] > arb(".00035")
        far = [slopes(2, outer, *p) for p in (normal, tilted)]
        assert far[1][3] - far[1][1] > arb(".00642")
        for row, vals in zip(
            near + far,
            [
                [0, 0.13858534, 0],
                [0, 0.13822991, 0],
                [0.01713047, 0.61617738, 0.01713047],
                [0.01064801, 0.61617738, 0.01707337],
            ],
            strict=True,
        ):
            assert all(
                abs(x - y) < arb("1e-7") for x, y in zip(row[1:4], vals, strict=True)
            )


def test_register_and_outside_pair():
    # At release the contrast is lost even keeping everyone except 288.
    d0, d1, d2, *_ = m.delta()
    assert not d0[1:, 1:].any() and d0[0, 0] == 0
    for d in (d0, d2):
        assert not m.local(d, [1, 2, 3]).any()
    for d, k in [(d0, 0), (d1, 1), (d2, 2)]:
        v = np.eye(6)[k] - np.eye(6)[k + 2]
        assert (
            abs(v @ d @ v / 2 - 0.25) < 1e-14
        )  # Four-basis comparison, match change -1/8.
