"""Exact rational examples for the finite screening implication. No simulation inputs."""
from fractions import Fraction as F


def response(lines, x, offset=0):
    return offset + sum(F(w) * x / (s * (s + x)) for s, w in lines)


def secant(lines, x, y):
    return (response(lines, y) - response(lines, x)) / (y - x)


def check_bound(lines, edge, x, y, z):
    assert 0 <= x < y < z and edge > 0
    assert all(s >= edge and w >= 0 for s, w in lines) and any(w > 0 for _, w in lines)
    weights = [F(w, (s + x) * (s + y)) for s, w in lines]
    observed = secant(lines, y, z) / secant(lines, x, y)
    expected = sum(v * F(s + x, s + z) for (s, _), v in zip(lines, weights)) / sum(weights)
    assert F(edge + x, edge + z) <= observed == expected < 1
    assert edge <= (observed * z - x) / (1 - observed)
    return observed


def main():
    one_line = [(2, 6)]
    two_lines = [(1, 1), (4, 10)]
    early = [F(0), F(1), F(3, 2)]
    for spectrum in (one_line, two_lines):
        assert [response(spectrum, x) for x in (0, 1, 2)] == early
        assert [response(spectrum, x, 7) - 7 for x in (0, 1, 2)] == early
        assert check_bound(spectrum, 1, 0, 1, 2) == F(1, 2)
        check_bound(spectrum, 1, 1, 2, 4)
    assert [response(spectrum, 4) for spectrum in (one_line, two_lines)] == [F(2), F(41, 20)]

    # Equal response at x=0,1. A single line at the lower edge reaches the
    # lower forecast exactly. Moving the line out approaches the upper one.
    for s in (1, 4, 99):
        calibrated = [(s, s * (s + 1))]
        assert response(calibrated, 1) == 1
        ratio = check_bound(calibrated, 1, 0, 1, 2)
        assert ratio == F(s, s + 2)
        assert response(calibrated, 2) == 1 + ratio
    assert response([(1, 2)], 2) == F(4, 3)

    # The half-height is tied to an independent total spectral strength.
    for spectrum, lo, hi in ((one_line, 2, 2), (two_lines, 2, 4)):
        plateau = sum(F(w, s) for s, w in spectrum)
        assert response(spectrum, lo) <= plateau / 2 <= response(spectrum, hi)
        assert response(spectrum, min(s for s, _ in spectrum)) <= plateau / 2
        assert response(spectrum, max(s for s, _ in spectrum)) >= plateau / 2

    # A dominant lowest line bounds the half-height even with an unknown upper tail.
    for upper in (3, 20, 10**6):
        edge = 2
        p = F(9, 10)
        spectrum = [(edge, p * edge), (upper, (1 - p) * upper)]
        assert sum(F(w, s) for s, w in spectrum) == 1
        assert response(spectrum, edge) < F(1, 2)
        assert response(spectrum, edge / (2 * p - 1)) > F(1, 2)
    weak_edge = [(1, F(1, 100)), (100, 99)]
    assert response(weak_edge, 50) < F(1, 2) < response(weak_edge, 100)

    # A scale-dependent subtraction can preserve every calibration and spoil the held point.
    def changed(x):
        return response(one_line, x) + x * (x - 1) * (x - 2)

    assert [changed(x) for x in (0, 1, 2)] == early and changed(4) == 26
    print("Matched readings at 0, 1, 2; held readings 2 and 41/20 at 4.")
    print("Lower edge 1 gives a sharp held interval [4/3, 2) from readings 0, 1.")
    print("A common offset cancels; the scale-dependent control gives 26 at 4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the examples.")
    main()
