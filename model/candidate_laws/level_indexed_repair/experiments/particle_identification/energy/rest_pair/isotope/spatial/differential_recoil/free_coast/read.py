"""Read the independently dated grating, wall and centroid meters."""

from fractions import Fraction as F
import gzip
import json
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parents[1] / "read.py"))
decode, clock = PREV["DECODE"], PREV["CLOCK"]
G = 2**23 - 1
PI = (F(3141592653589793238, 10**18), F(3141592653589793239, 10**18))
CODE = F(1, 2**19) + F(2, 10**8)
WRAP_ERR = F(1, 2**36) + F(1, 10**11)


def band(x, e):
    return x - e, x + e


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def times(k, a):
    return k * a[0], k * a[1]


def contains(a, x):
    return a[0] <= x <= a[1]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def sine(x):
    val = sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(7))
    return val - x**15 / factorial(15), val


def calibration(row, k):
    theta = times(F(2 * k, 8192), PI)
    c, s = row
    assert max(theta) < 1 and contains(band(F(s, G), F(1, G)), sine(theta[0])[0])
    assert contains(band(F(s, G), F(1, G)), sine(theta[1])[1])
    assert contains(band(F(c, G), F(1, G)), PREV["cosine"](theta[0])[1])
    assert contains(band(F(c, G), F(1, G)), PREV["cosine"](theta[1])[0])
    return times(16, theta)


def boundary(leak):
    # Usable throughout both one-dwell flights, including their intervening
    # diagonal grating. No hop can bridge distance d in fewer than d steps.
    d = 2016
    tail = F(512**d, factorial(d)) / (1 - F(512, d + 1))
    assert tail < F(1, 10**100)
    amp = F(2, 10**7)
    assert F(leak, 2**44) + F(1, 2**45) + F(1, 10**14) < (amp - tail) ** 2
    # Momentum P on the directional Fourier ports has norm pi/h. Opening
    # the two exterior bonds acts on the packet with norm 128 * ||wall||.
    wall_variation = 2 * 256 * 16 * PI[1] * amp
    assert wall_variation < F(52, 10**4)
    # The spatial-current commutator gives |acceleration| <= K² h P_wall /2.
    assert 2048 * amp**2 < F(1, 10**10)
    return wall_variation


def measures(codes):
    rows = {}
    quanta = {k: calibration(codes[f"standard/{k}"], k) for k in (0, 256, 512)}
    for arm, ks in (("interior", (0, 256, 512)), ("wall", (0, 512))):
        for k in ks:
            row = codes[f"{arm}/{k}"]
            assert len(row) == 13
            xx = [band(F(z, 2**18), CODE) for z in row[:5]]
            p = [band(F(z, 2**18), CODE) for z in row[5:11]]
            wrap = band(F(row[11], 2**35), WRAP_ERR)
            wrap = (max(F(0), wrap[0]), wrap[1])
            assert wrap[1] < F(1, 1000)
            jump = minus(p[3], p[2])
            # One cyclic shift crosses the upper end of the Fourier
            # branch for exactly the observed population in its top k ports.
            lost = (32 * PI[0] * wrap[0], 32 * PI[1] * wrap[1])
            prediction = minus(quanta[k], lost)
            assert overlap(jump, prediction)
            pre, post = minus(xx[2], xx[0]), minus(xx[4], xx[2])
            if arm == "interior":
                boundary(row[12])
                for left, right in ((0, 1), (1, 2), (3, 4), (4, 5)):
                    assert row[5 + left] == row[5 + right]
                    assert max(map(abs, minus(p[left], p[right]))) < F(39, 10**7)
                for start in (0, 2):
                    assert overlap(
                        minus(xx[start + 1], xx[start]),
                        minus(xx[start + 2], xx[start + 1]),
                    )
                if not k:
                    assert overlap(pre, post)
                if k == 256:
                    assert contains(post, 0)
                if k == 512:
                    assert overlap(post, (-pre[1], -pre[0]))
            else:
                assert minus(p[2], p[0])[0] > F(57, 10)
            rows[arm, k] = (pre, post, jump, minus(post, pre), minus(p[2], p[0]))
    pre, post, dp, dv, _ = rows["interior", 512]
    assert min(dp + dv) > 0
    inertia = dp[0] / dv[1], dp[1] / dv[0]
    return pre, post, dp, dv, inertia, rows["wall", 0][-1]


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        raw = json.load(stream)
    ref = None
    for level in ("4", "202"):
        for who in ("Ada", "Bea"):
            word = {}
            for name, arm in raw[level].items():
                book = arm["books"][who]
                t = clock(book)
                word[name] = decode(book)
                assert len(t["sample"]) == len(t["read"]) == len(word[name])
                assert max(t["sample"]) < min(t["read"])
            assert ref is None or word == ref
            ref = word
    for label, bounds in zip(
        (
            "Before coast",
            "After coast",
            "Kick momentum",
            "Velocity change",
            "Finite inertia",
            "Wall control before grating",
        ),
        measures(ref),
        strict=True,
    ):
        print(label, PREV["show"](bounds, 8))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
