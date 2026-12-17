"""Two drops and two apertures. Frozen small projections, no file dependencies."""

from math import pi, sin, sqrt

A, B, C = 0.75, 0.875, 0.9375
L, M, R, STOP = (sin(pi * i / 48) for i in (12, 14, 18, 20))

# AC relay, stations 12, 14, 18. Corrected H and outward-rounded widths.
H = {
    "transfer": (0.000320619738351, -0.000626720604183, -0.000610800946071),
    "load": (3.454603851746769, 2.919799398854165, 1.459910710464632),
}
ERROR = (0.021800, 0.018860, 0.011633)

# Public blank totals at (-1/16,+1/16), first two enclosing apertures.
BLANK = {
    "transfer": {
        "clock": ((137271255, 131154387), (136136894, 132308266)),
        "offset": ((137280774, 131155338), (136145236, 132302524)),
    },
    "load": {
        "clock": ((138727150, 129707042), (142199059, 126242668)),
        "offset": ((138726931, 129704663), (143469361, 124969844)),
    },
}
# Calibration half-widths on the two route weights, rounded up.
CAL = ((0.001983, 0.003643), (0.001542, 0.002662))


def z(r):
    return 1 / sqrt(1 - r * r)


def f(r):
    return (2 * r * r - 1) * z(r) / r


def bracket(mode):
    """No fit or assumption on the sign of the monotone change."""
    h = H[mode]
    nodes = (L, M, R)
    limits = []
    for i in (0, 1):
        d = f(nodes[i + 1]) - f(nodes[i])
        limits.extend(
            (h[i] - h[i + 1] + sign * (ERROR[i] + ERROR[i + 1])) / d for sign in (-1, 1)
        )
    return min(limits), max(limits)


def aperture(mode, reader):
    """First two cuts only. Convert the entropy intercept to finite relay units."""
    y = 0.0
    error = 0.0
    for r, sign, counts, widths in zip(
        (A, B), (-1, 1), BLANK[mode][reader], CAL, strict=True
    ):
        coeff = r * z(r) / (z(B) - z(A))
        y += sign * coeff * (counts[0] - counts[1]) * 4 / 2**27
        error += coeff * (0.00021 * 16 + sum(widths) / 2 + 2**-24)
    gain = sin(pi / 24) / (pi / 24)
    return (y - error) * gain, (y + error) * gain


def test_order():
    assert L < A < M < B < R
    assert M**3 * (f(R) - f(M)) > 0.731
    assert z(B) - z(A) < 0.554
    # Neither aperture lies at the intermediate station.
    for mode in H:
        lo, hi = bracket(mode)
        truth = 0 if mode == "transfer" else sin(pi / 24) / (pi / 24)
        assert lo < truth < hi
        x, y = aperture(mode, "clock")
        assert x < truth < y
        x, y = aperture(mode, "offset")
        if mode == "transfer":
            assert -0.075 < lo < 0 < hi < 0.078 and x < 0 < y
        else:
            assert 0.922 < lo < hi < 1.074 and x > 1.214


def test_hidden_redistribution():
    # Alter a unit exterior plateau without altering any sampled relay depth.
    a = (z(B) - z(A)) / (4 * (z(B) - z(M)))
    b = -a * (f(B) - f(M)) / (f(R) - f(B))
    c = ((z(C) - z(B)) / 4 - b * (z(R) - z(B))) / (z(C) - z(R))
    d = -c * (f(C) - f(R)) / (f(STOP) - f(C))
    assert min(a, b, c, d) > -0.6
    for x, y, u, v, w in ((a, b, M, B, R), (c, d, R, C, STOP)):
        assert abs(x * (f(v) - f(u)) + y * (f(w) - f(v))) < 1e-13
    total = 0
    prev = M
    for increment, end in ((a, B), (b, R), (c, C)):
        total += increment * (z(end) - z(prev))
        if end in (B, C):
            assert abs(total / z(end) - (1 - z(A) / z(end)) / 4) < 1e-14
        prev = end


if __name__ == "__main__":
    test_order()
    test_hidden_redistribution()
    for name in H:
        print(name, bracket(name), aperture(name, "clock"), aperture(name, "offset"))
