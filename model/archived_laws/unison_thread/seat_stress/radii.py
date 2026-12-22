"""Which comparisons carry the change of fluctuation cost on write 3?"""

import json
from math import log

import numpy as np

from . import cross, cross_run, innovation
from .matched import norm


def changes(panel, mesh, c):
    low, high = mesh.pair.T
    moments = []
    words = []
    measured = []
    odd = []
    working = []
    for rec in panel:
        slot = (rec["lab"][2, low] == high[:, None]).argmax(1)
        code = rec["word"][2, low, slot].astype(int)
        a, b, x = code // 27, code // 9 % 3, code // 3 % 3
        gain = x - a
        np.testing.assert_array_equal(gain, rec["gain"][2])
        m = (b - a) / 2
        r = gain - m
        opening = (rec["lo"] + rec["hi"]) / 2
        j = innovation.meter(c, opening[2:3], opening[3], rec["rate"][2:3])[0]
        words.append(code[310])
        moments.append(r**2 / 12)
        measured.append(r * (j - m) / 12)
        odd.append((a + b) % 2)
        working.append(gain * (opening[2] + rec["close"][2]) / 12)
    equal = np.isin(words, [0, 40])
    if equal.sum() != 4:
        raise ValueError("unbalanced")
    out = {}
    for name, data in (
        ("odd", odd),
        ("Q", moments),
        ("meter", measured),
        ("work", working),
    ):
        values = np.stack(data)
        slope = values[equal].mean(0) - values[~equal].mean(0)
        out[name] = dict(contact=float(slope[310]), outside=norm(np.delete(slope, 310)))
    return out


def report():
    data = list(cross_run.read())
    mesh, _, c, _, _ = cross.geometry(json.loads(data[0]["header"].item()))
    ok = [True] + [row["eligible"] for row in cross.report()["rows"]]
    return dict(
        panels=[
            dict(d=d, **changes(data[8 * i : 8 * (i + 1)], mesh, c))
            for i, d in enumerate(cross_run.STEPS)
            if ok[i]
        ],
        entropy_slope=-log(2),
        two_radius_error_floor=log(2) / 3,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
