"""Two cumulative face readings and a gain-free shear-arm control."""

from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SOURCE = "62a23c6f777e15197d512a2b017175b630079e9b8197082de98df25fdcb82dc4"
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
DEN = 10**9
READINGS = (8729713, 40900324)


def contrast(positive, negative):
    return tuple((x - y) / 2 for x, y in zip(positive, negative, strict=True))


def determinant(plus, minus):
    return plus[0] * minus[1] - plus[1] * minus[0]


def control():
    # The backgrounds may vary with stop and source, but not with pilot sign.
    def on_arm(s, gain, slip):
        def pilot(t):
            return [
                s + 2 * j + t * gain * (F(k, DEN) + j * slip)
                for j, k in enumerate(READINGS)
            ]

        return contrast(pilot(1), pilot(-1))

    plus = on_arm(1, 1, 0)
    minus = on_arm(-1, 2, 0)
    changed = on_arm(-1, 2, F(1, 1000))
    return dict(
        fixed=float(determinant(plus, minus)),
        late_filter=float(determinant(plus, changed)),
    )


# Local face numbers. Each row gives one identifying owner/slot, area,
# full perimeter and multiplicities to source and receiver, respectively.
FACES = (
    (1597150785, 0, 1, 6, 0, 0),
    (1597150786, 0, 2, 10, 0, 0),
    (1597150784, 2, 2, 10, 1, 2),
    (1597150788, 2, 3, 14, 2, 0),
    (1597150784, 1, 1, 6, 1, 0),
    (1597151113, 1, 1, 6, 1, 0),
    (1597150338, 0, 5, 18, 1, 0),
    (1597150792, 2, 2, 10, 0, 1),
    (1597172097, 1, 4, 16, 0, 2),
    (1597172100, 1, 1, 6, 0, 1),
    (1597150792, 1, 1, 6, 0, 2),
    (1597172101, 0, 1, 6, 0, 1),
    (1597172105, 1, 1, 6, 0, 1),
)
# All shared sides from a source neighbour to a receiver neighbour.
CROSS = ((3, 2, 1), (3, 7, 3), (2, 8, 1), (2, 7, 1), (4, 2, 2))


def paths():
    a, d, x, y = zip(*(f[2:] for f in FACES), strict=True)
    two = sum(F(i * j, k) for i, j, k in zip(x, y, a, strict=True))
    diag = sum(
        F(x[i] * y[i], a[i]) * (F(d[0], a[0]) + F(d[i], a[i]) + F(d[1], a[1]))
        for i in range(2, len(a))
    )
    off = sum(F(x[i] * k * y[j], a[i] * a[j]) for i, j, k in CROSS)
    return two / 81, 6 * two / 81 - (diag - off) / 729


def report():
    x, y = paths()
    return dict(
        release="20261203-electric-seams-v1",
        run="level202-r13952",
        seed=2026120202,
        shot=0,
        manifest_sha256=MANIFEST,
        angular_pulses_sha256=SOURCE,
        teams=[[1597151118, 0], [1597150786, 0]],
        indices=[2, 3],
        denominator=DEN,
        signed_numerators=READINGS,
        reconstructed=[float(k) / sqrt(2) for k in (x, y)],
        ratio=str(y / x),
        supplied_controls=control(),
        recorded_shear_face_comparison=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
