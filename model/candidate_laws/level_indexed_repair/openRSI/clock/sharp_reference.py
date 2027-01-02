"""Optional exact extremizer certificate for the full space of quadratics."""

from fractions import Fraction as F
from functools import cache
from pathlib import Path
from runpy import run_path

r = run_path(str(Path(__file__).resolve().with_name("reference_floor.py")))
D, eta, low = r["D"], r["ERROR"], r["LOW"]
signs = (-1, 1, 1, -1, 1, -1, 1, -1, -1)


def check():
    r["check"]()
    table = list(r["nodes"]())
    inverses = [r["inverse"]([table[i] for i in ids]) for ids in r["BASES"]]
    ids = r["BASES"][4]
    den, cols = inverses[4]
    norms = [F(D * sum(map(abs, c)), den) for c in cols]
    s = sum(norms)
    assert eta * s < F(1, 2)
    error_ratio = eta * (1 + s / (1 - eta * s))
    for i, row in enumerate(table):
        if i not in ids:
            val = F(
                sum(t * r["dot"](row, c) for c, t in zip(cols, signs, strict=True)), den
            )
            assert abs(val) + error_ratio * s < 1

    @cache
    def corner(i, j):
        cos = r["cosine"]
        y = r["features"](cos(i / 2), cos((1 - i) / 2), 2 * j / 5)
        b = min(
            F(sum(abs(r["dot"](y, c)) for c in columns), d) for d, columns in inverses
        )
        signed = min(
            t * F(r["dot"](y, c), den) / norm
            for c, t, norm in zip(cols, signs, norms, strict=True)
        )
        return b, signed

    def cover(i, j, h, depth):
        labels = [corner(u, v) for u in (i, i + h) for v in (j, j + h)]
        b = max(x for x, _ in labels)
        interp = F(203, 100) * h * h
        if b + (18 * (1 + b) * eta + interp) * low < low:
            return (1, 0)
        if min(y for _, y in labels) > error_ratio + interp / (1 - eta * s):
            return (0, 1)
        assert depth < 23
        d = h / 2
        return tuple(
            map(
                sum,
                zip(
                    *(cover(u, v, d, depth + 1) for u in (i, i + d) for v in (j, j + d))
                ),
            )
        )

    print("Low and signed boxes:", cover(F(0), F(0), F(1), 0))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
