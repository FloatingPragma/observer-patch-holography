"""Exact enclosures from dated observer codes; the mass is in chamber units."""

from fractions import Fraction as F
import gzip
import json
from math import acos, ceil, floor, factorial
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CH = HERE.parents[5] / "openwave/chamber"
OLD = run_path(str(CH / "line_weights/pulsed/read.py"))
DECODE, CLOCK = OLD["PREVIOUS"]["decode"], OLD["CLOCK"]
T, G = F(1, 8192), 2**23 - 1
# Richardson's two-delay bound for an operator norm <=1280, with half a
# converter count at each dwell and a numerical energy allowance of 1e-6.
ERR = T**4 * 1280**5 / 288 + F(3, 2) / (G * T) + F(1, 10**6)


def cosine(x):
    assert 0 <= x <= 2
    even = sum((-1) ** k * x ** (2 * k) / factorial(2 * k) for k in range(11))
    return even - x**22 / factorial(22), even


def spacing(c):
    # Floating acos proposes endpoints only. The alternating cosine series
    # checks them with rational arithmetic on the enrolled small-spacing branch.
    scale = 10**9
    lo = F(floor(acos(float(c[1])) / 24 * scale) - 2, scale)
    hi = F(ceil(acos(float(c[0])) / 24 * scale) + 2, scale)
    assert cosine(24 * lo)[0] >= c[1] and cosine(24 * hi)[1] <= c[0]
    return lo, hi


def work(book):
    codes = DECODE(book)
    assert len(codes) == 8
    clock = CLOCK(book)
    assert len(clock["read"]) == len(clock["sample"]) == 8
    assert max(clock["sample"]) < min(clock["read"])
    means = [
        (8 * b - a) / (3 * T * G) for a, b in zip(codes[::2], codes[1::2], strict=True)
    ]
    return [
        (x - 2 * ERR, x + 2 * ERR)
        for x in (means[1] - means[0], (means[2] + means[3]) / 2 - means[0])
    ]


def intersect(bounds):
    lo, hi = max(x for x, _ in bounds), min(x for _, x in bounds)
    assert lo <= hi
    return lo, hi


def show(a, digits=8):
    s = 10**digits
    return f"[{floor(a[0] * s) / s:.{digits}f}, {ceil(a[1] * s) / s:.{digits}f}]"


def main():
    assert __debug__
    fresh = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = OLD["open_books"]("books.json.gz")
    earlier = json.loads((CH / "books.json").read_bytes())["arms"]
    signature = []
    for level in (4, 202):
        prior = next(
            x for x in earlier if x["level"] == level and x["label"] == "original"
        )
        for who in ("Ada", "Bea"):
            commissioning = OLD["PREVIOUS"]["estimate"](
                prior["settings"], DECODE(prior["books"][who])
            )
            assert 0.0624 < commissioning["h"][0] <= commissioning["h"][1] < 0.0626
            K, H, M, works, gradients = {}, {}, {}, {}, {}
            for label in ("red", "higher", "level 6"):
                a, b = work(fresh[str(level)][label]["books"][who])
                z = DECODE(old[str(level)][label]["books"][who])[1]
                g = F(z + 1, OLD["GAIN"][1])
                assert 0 < g < 1 and min(*a, *b) > 0
                c = (1 - 2 * b[1] / a[0], 1 - 2 * b[0] / a[1])
                h = spacing(c)
                k = (a[0] / 2, a[1] / (2 * (1 - g)))
                m = (1 / (k[1] * h[1] ** 2), 1 / (k[0] * h[0] ** 2))
                K[label], H[label], M[label], works[label], gradients[label] = (
                    k,
                    h,
                    m,
                    (a, b),
                    g,
                )
            k, h, m = [
                intersect([table["red"], table["higher"]]) for table in (K, H, M)
            ]
            # Held level 6: predict π and ±24 work from previous packets and
            # its already published gradient, before using its new return codes.
            g = gradients["level 6"]
            held = (
                (2 * k[0] * (1 - g), 2 * k[1]),
                (
                    k[0] * (1 - g) * (1 - cosine(24 * h[0])[1]),
                    k[1] * (1 - cosine(24 * h[1])[0]),
                ),
            )
            for forecast, observed in zip(held, works["level 6"], strict=True):
                assert forecast[0] <= observed[0] <= observed[1] <= forecast[1]
            intersect((m, M["level 6"]))
            joint = intersect(M.values())
            isotope = (
                F("3670.482967655")
                * (1 + F("1836.152673426"))
                / (F("1836.152673426") * (1 + F("3670.482967655")))
            )
            assert joint[0] * isotope > joint[1]
            control = work(fresh[str(level)]["higher staggered"]["books"][who])
            for positive, negative in zip(works["higher"], control, strict=True):
                assert negative[1] < 0
                intersect((positive, (-negative[1], -negative[0])))
            signature.append((K, H, M, works, held, control, joint))
    assert signature == [signature[0]] * 4
    K, H, M, works, held, control, joint = signature[0]
    for label in K:
        print(
            label,
            "π work",
            show(works[label][0]),
            "±24 work",
            show(works[label][1]),
            "K",
            show(K[label]),
            "h",
            show(H[label]),
            "mass",
            show(M[label]),
        )
    print("Held level-6 forecasts", *(show(x) for x in held))
    print("Higher staggered control", *(show(x) for x in control))
    print(
        "Common mass interval",
        show(joint),
        "max fractional separation",
        show((0, joint[1] / joint[0] - 1)),
    )
    return K, joint


if __name__ == "__main__":
    main()
