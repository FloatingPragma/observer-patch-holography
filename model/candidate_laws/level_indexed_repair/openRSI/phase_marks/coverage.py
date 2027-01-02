"""Coverage of signed flips by enclosed energy. Synthetic operators and actual endpoints."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("resets.py")))


def matrices():
    # Unnormalized state (x+iy,z). Off-diagonal element u+iv.
    # A has both diagonal elements 2. B has both zero and need not be positive.
    def value(x, y, z, u, v):
        return 2 * z * (x * u + y * v)

    sharp = set()
    for x, y, z, a, b, u, v in product((-1, 0, 1), repeat=7):
        n = x * x + y * y + z * z
        if not n:
            continue
        E = 2 * n + value(x, y, z, a, b)
        outside = value(x, y, z, u, v)
        change = -value(x, y, z, a + u, b + v)
        rate = 2 * z * (x * (b + v) - y * (a + u))
        for sign in (-1, 1):
            xp, yp = sign * y, -sign * x
            turned = 2 * n + value(xp, yp, z, a, b)
            loss = outside - value(xp, yp, z, u, v)
            assert sign * rate == E - turned + loss + change
            assert E >= 0 and turned >= 0
            assert loss**2 <= 2 * (u * u + v * v) * n * n
            if loss > 0 and loss**2 == 2 * (u * u + v * v) * n * n:
                sharp.add(sign)
            if u == v == 0:
                assert sign * rate <= E + change
    assert sharp == {-1, 1}


def bound():
    R["books"]()
    tangent = R["F"]["optical"](0)
    near = R["F"]["optical"](Q(3, 100))
    assert tangent > Q(2411, 1000) and near > Q(213, 100)
    upper = Q(141422, 100000)
    assert upper**2 > 2
    w, z, eta = Q(12, 13), Q(5, 13), Q(4, 5)
    assert w * w + z * z == 1 and 2 * eta**2 > 1
    price = 2 * z * (w - eta)
    assert price == Q(16, 169)
    assert 18 * 7**2 * 8 * price > 668
    price = Q(76, 100)
    assert price * (4 - price) < (R["F"]["LOW"] / 2) ** 2
    assert 18 * 7**2 * 8 * price > 5362
    for c, err, leak in [(tangent, 0, 0), (near, Q(1, 10000), Q(1, 10))]:
        price = 1 - 2 * err - upper * leak
        assert price > 0
        for j, n in [(7, 8), (5, 12), (3, 13)]:
            time_squared = 8 * j * n * c * price
            release = 18 * j * j * n * price
            print(
                j,
                n,
                "time squared above",
                float(time_squared),
                "release at least",
                float(release),
            )
            if j == 7:
                if leak:
                    assert time_squared > 28**2 and release > 6056
                else:
                    assert time_squared > 32**2 and release == 7056


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    matrices()
    bound()
