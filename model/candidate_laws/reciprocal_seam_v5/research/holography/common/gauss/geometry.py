"""Compact tube, charge ball and normal disk checks in the joint order chart."""

from ..join import placement as z


def midpoint_clear(a, b, u, v, r):
    """Strictly more than r between midpoint of ab and segment uv, in chart numerator units."""
    # All displacements are doubled to keep integer arithmetic.
    x = [i + j - 2 * k for i, j, k in zip(a[:3], b[:3], u[:3], strict=True)]
    d = [2 * (j - i) for i, j in zip(u[:3], v[:3], strict=True)]

    def dot(x, y):
        return sum(p * q for p, q in zip(x, y, strict=True))

    h = dot(d, d)
    m = max(0, min(h, dot(x, d)))
    return h * (dot(x, x) - (2 * r) ** 2) - 2 * m * dot(x, d) + m * m > 0


def check(sites, edges, base):
    p = {k: z.ROWS[z.KEYS.index(k + base)] for k in sites}
    n = z.UNIT
    assert z.CUT == -10 and n == 10**9
    for i in sites:
        for j in sites:
            if i != j:
                assert z.d2(p[i], p[j]) > (n * 49 // 100) ** 2
    for i, j in edges:
        a, b = p[i], p[j]
        # Both endpoint diamonds contain the segment with a half-unit to spare,
        # even allowing 2e-6 for conformal time perturbation.
        r = min(a[3], b[3]) - z.CUT * n - n // 2 - 2_000
        assert r > 0 and r * r > z.d2(a, b)
        for u, v in edges:
            if (i, j) != (u, v):
                assert midpoint_clear(a, b, p[u], p[v], n * 13 // 100)
    return {
        "spatial_convolution_radius": "1/100",
        "disk_and_ball_radius": "1/20",
        "time_half_duration": "1/100",
        "separation_gt": "49/100",
        "foreign_segment_distance_gt": "13/100",
        "diamond_allowance_gt": "1/2",
        "comparisons": len(edges) * (len(edges) - 1),
    }
