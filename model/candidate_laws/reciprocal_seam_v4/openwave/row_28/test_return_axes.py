"""Conditional 02-odd axes from complete lower flags, without sector matrices."""

from collections import Counter
from fractions import Fraction as F
from functools import cache

LINKS = ((0, 2), (4, 5), (0, 1), (2, 4), (3, 5))
HOME = 50  # lower at 1, 4, 5


@cache
def sweep(start):
    """All next masks and the corresponding sequence of neutral operations.

    Each tree cut is served once. The change in either side's lower count
    determines its transfer. Electric amplitudes are scalar on this history.
    With three lowers and initial |E| <= 1, any cut has |E| <= 10. Hence
    |d| <= 69/216 for opposite charges, so 0 < w < pi/2 in both panels.
    Both stay and transfer then have strictly positive probability.
    """
    paths = [(start, ())]
    for i, j in LINKS:
        edge = (1 << i) | (1 << j)
        step = []
        for mask, ops in paths:
            if not mask & edge:
                step.append((mask, ops + ((i, j, "turn"),)))
            else:
                step.append((mask, ops))
                if mask & edge != edge:
                    step.append((mask ^ edge, ops + ((i, j, "swap"),)))
        paths = step
    assert len(dict(paths)) == len(paths)
    return tuple(paths)


def axis(ops):
    """Pull the unnormalized difference (1,-1,0) back through neutral places."""
    v = [(0, 0)] * 6  # Gaussian integers with a common dyadic denominator
    v[0], v[2] = (1, 0), (-1, 0)
    den = 1
    for i, j, kind in reversed(ops):
        if kind == "swap":
            v[i], v[j] = v[j], v[i]
            continue
        # Adjoint turn ((1+i)I + (1-i)Swap)/2.
        (x, y), (u, w) = v[i], v[j]
        v = [(2 * a, 2 * b) for a, b in v]
        v[i] = (x - y + u + w, x + y - u + w)
        v[j] = (x + y + u - w, -x + y + u + w)
        den *= 2
    assert all(v[i] == (0, 0) for i in (1, 4, 5))
    assert all(sum(z) == 0 for z in zip(*v, strict=True))
    assert sum(x * x + y * y for x, y in v) == 2 * den**2
    # Q†v / sqrt(2) has entries (a+ib)/(2 den), (c+id)/(2 sqrt(3) den).
    (x, y), (u, w), (r, s) = v[0], v[2], v[3]
    a, b, c, d = x - u, y - w, x + u - 2 * r, y + w - 2 * s
    return (
        F(a * c + b * d, 6 * den**2),
        F(a * d - b * c, 6 * den**2),
        F(3 * (a * a + b * b) - c * c - d * d, 12 * den**2),
    )


def axes():
    """First returns by sweep four. Omit the initial mask, include the final 50.

    Values are (nX/sqrt(3), nY/sqrt(3), nZ) for (m + n.r)/2 conditional
    on this particular complete history, with no weighting by its frequency.
    """
    out = {}

    def visit(mask, history, ops):
        for end, step in sweep(mask):
            path = history + (end,)
            if end == HOME:
                out[path] = axis(ops + step)
            elif len(path) < 4:
                visit(end, path, ops + step)

    visit(HOME, (), ())
    return out


def test_first_returns_and_axes():
    table = axes()
    assert Counter(map(len, table)) == {1: 1, 2: 7, 3: 67, 4: 663}
    assert [len({v for k, v in table.items() if len(k) <= n}) for n in range(1, 5)] == [
        1,
        2,
        5,
        13,
    ]
    for history, (x, y, z) in table.items():
        assert history[-1] == HOME and HOME not in history[:-1]
        assert all(mask.bit_count() == 3 for mask in history)
        assert 3 * (x * x + y * y) + z * z == 1


def test_third_sweep_has_four_independent_readings():
    # In columns (1, nX/sqrt(3), nY/sqrt(3), nZ), subtract the immediate
    # return row. The three surviving rows give this 3 by 3 determinant.
    table = axes()
    x, y, z = [
        tuple(a - b for a, b in zip(table[h], table[(HOME,)], strict=True))
        for h in ((14, HOME), (26, 14, HOME), (14, 14, HOME))
    ]
    determinant = sum(
        x[i] * (y[i - 2] * z[i - 1] - y[i - 1] * z[i - 2]) for i in range(3)
    )
    assert determinant == F(9, 16)


def test_phase_convention():
    table = axes()
    assert table[(HOME,)] == (0, 0, 1)
    # All three lowers cross and return. The forward neutral turns are
    # T23 T02 on the original slots, giving spinor (-1+3i, sqrt(3)(1-i))/4
    # for the pulled-back sign, with Pauli Y[0,1] = -i.
    assert table[(13, HOME)] == (F(-1, 2), F(-1, 4), F(1, 4))
