"""Check the four-state reduction and both polynomial certificates."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

TOOLS = run_path(str(Path(__file__).resolve().parents[1] / "analytic.py"))
X = Q(4, 5) ** 5
CASES = {
    "001011": {"00123", "01213"},
    "010011": {"01223"},
    "010100": {"01012", "01023", "01213"},
    "0011010": {"00112", "00123"},
    "0100101": {"01203", "01223"},
    "0110010": {"01122", "01233"},
    "0110111": {"01102", "01123", "01203"},
}


def screen():
    words = list(TOOLS["shortest"]())
    assert len(words) == 16 and set(CASES) <= set(words)
    for w in words:
        covered = (
            "0001" in w or "1110" in w or sum(i != j for i, j in zip(w, w[1:])) <= 2
        )
        assert covered == (w not in CASES)
        if not covered:
            owners = {"".join(map(str, h[:5])) for h in TOOLS["assignments"](w)}
            assert owners == CASES[w], (w, owners)
    for word in ("01011", "10011", "11001"):
        assert TOOLS["dc"](word) == 4
    assert Q(81, 256) < X
    y = 1 / (1 - X)
    assert (1 + X * y) ** 2 / (4 * X) - X * y * y < 1
    print(
        len(words),
        "shortest words,",
        len(CASES),
        "left,",
        sum(map(len, CASES.values())),
        "owner patterns",
    )


def scalar():
    x = X
    h = 1 / (4 * x)
    lo = Q(417, 1000)
    assert 1 - 1 / (16 * x**2) > lo
    assert x * (1 - x) / (1 - 2 * x) > Q(63, 100)
    assert 1 - x - x * 2 < Q(17, 1000)
    assert 4 * x * x > Q(3, 7)
    assert h > 2 * x and 1 - 4 * x / 3 < Q(4, 7)
    for r in (Q(35, 100), Q(60, 100)):
        for u in (lo, 1 - x):
            assert h * (u + r * (1 - x - u)) < x + r * u
        assert h * max(r, (1 + r) ** 2 / 4, 1 - (1 - r) * 2 * x) < x + r * lo
        assert r * (1 - r) > (h - x) ** 2
    assert (lo - x) < Q(60, 100) * (2 * lo + x - 1)
    assert (1 + Q(35, 100)) ** 2 / 4 < x + Q(35, 100) * lo


class Poly(dict):
    def __add__(a, b):
        z = Poly(a)
        for k, v in num(b).items():
            z[k] = z.get(k, 0) + v
        return z

    __radd__ = __add__

    def __neg__(a):
        return Poly({k: -v for k, v in a.items()})

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return -a + b

    def __mul__(a, b):
        z = Poly()
        for (i, j), x in a.items():
            for (m, n), y in num(b).items():
                z[i + m, j + n] = z.get((i + m, j + n), 0) + x * y
        return z

    __rmul__ = __mul__

    def __pow__(a, n):
        return num(1) if n == 0 else a * a ** (n - 1)


def num(a):
    return a if isinstance(a, Poly) else Poly({(0, 0): a})


u = Poly({(1, 0): 1})
v = Poly({(0, 1): 1})


# (x - b(1-b)) (2u + x/b -1) > (u-x)(b-u), 417/1000 <= u <=b<=1
def first():
    D = 1000 * 3125 * (1 + u) * (1 + v)
    U = 3125 * (417 + 1000 * u) * (1 + v)
    B = 3125 * (417 + 1000 * u + 1000 * v * (1 + u))
    X = 1000 * 1024 * (1 + u) * (1 + v)
    R = (X * D - B * (D - B)) * ((2 * U - D) * B + X * D) - (U - X) * (B - U) * B * D
    return R


def second():
    d = 3125 * 2101 * (1 + u)
    x = 1024 * 2101 * (1 + u)
    t = 1024 * 3125 + 2101 * 2101 * u
    X = x * (t - x) * (1 + v)
    T = t * (t - x) * (1 + v)
    B = x * t + v * d * (t - x)
    D = d * (t - x) * (1 + v)
    C = B * (D - B)
    R = (X * D - C) * X * (B - D + X + T) * D - (T * D - C) * (
        T * (D - X - T) * (B - D + X + T) + X * (B - T) * (D - T)
    )
    return R


def check():
    screen()
    scalar()
    for polynomial, i, j in ((first(), 4, 4), (second(), 10, 5)):
        assert set(polynomial) == {(a, b) for a in range(i + 1) for b in range(j + 1)}
        assert min(polynomial.values()) >= 0
        assert min(polynomial[a, b] for a in (0, i) for b in (0, j)) > 0
        print("Nonnegative coefficients", len(polynomial), "with positive corners")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
