"""Finite sample costs for the weak central contrast, with hidden launch labels."""

from fractions import Fraction as R
from functools import cache
import json
from math import comb
from pathlib import Path

from . import boundary_read as b

OUT = Path(__file__).with_suffix(".json")
KEEP = 48


@cache
def conditional(k, rival):
    """False negative, false positive given k informative trials. Fair ties."""
    lost = false = 0
    for j in range(k + 1):
        a = 499**j * 13 ** (k - j)
        c = rival**j * (512 - rival) ** (k - j)
        n = comb(k, j)
        lost += n * a * ((a < c) * 2 + (a == c))
        false += n * c * ((a > c) * 2 + (a == c))
    return lost, false


def risk(n, m, rival):
    # Common denominator. Do not assume the unexamined tail is zero.
    den = 729**n
    miss = wrong = mass = 0
    for k in range(min(n, KEEP) + 1):
        w = comb(n, k) * (2 * m) ** k * (729 - 2 * m) ** (n - k)
        mass += w
        a, c = conditional(k, rival)
        miss += w * a * 512 ** (KEEP - k)
        wrong += w * c * 512 ** (KEEP - k)
    scale = den * 2 * 512**KEEP
    return R(miss, scale), R(wrong, scale), R(den - mass, den)


def boundary_risk(data):
    # One tracial reference per basis. The common failure flag has no contrast.
    a, c = [data["cases"][key]["mask_per_basis"] for key in ("inner", "dephased")]
    chi = R(0)
    for u, v in zip(a, c, strict=True):
        for k, (x, y) in enumerate(zip(u, v, strict=True)):
            ref = R(2 ** (3 - k.bit_count()), 27)
            chi += ((R(x) - R(y)) / 128) ** 2 / ref / 36
    # Independent trials multiply 1+chi². Bound the binomial by a geometric sum.
    return chi


def read():
    data = json.loads(b.OUT.read_bytes())
    out = []
    for m, rival, n in [(1, 13, 939), (3, 13, 313), (1, 256, 2552), (3, 256, 850)]:
        a, c, tail = risk(n, m, rival)
        old, x, y = risk(n - 1, m, rival)
        assert (a + c) / 2 + tail < R(1, 20) < (old + x) / 2
        assert max(tail, y) < R(1, 10**24)
        out.append(
            dict(
                pairs=m,
                rival="opposite" if rival == 13 else "uniform",
                trials=n,
                miss_e10=round(a * 10**10),
                false_e10=round(c * 10**10),
                mean_e10=round((a + c) * 5 * 10**9),
                previous_mean_e10=round((old + x) * 5 * 10**9),
            )
        )
    chi = boundary_risk(data)
    x = 13952 * chi
    assert x < 1
    return dict(
        chart=data["chart"],
        amplitude="1/128",
        trials_assumed="independent preparations without launch labels",
        cutoff=KEEP,
        tail_less_than="1e-24",
        risk_scale="1e-10",
        five_percent=out,
        coarse_chi_squared=str(chi),
        coarse_tv_squared_at_13952_at_most=str(x / (4 * (1 - x))),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
