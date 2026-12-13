"""Compare electric separation slopes through a whole sweep and a changed contact."""

from cmath import exp, phase
from collections import defaultdict
from functools import cache
from math import hypot, cos, sin, sqrt, asin

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, PHASE_DENOMINATOR
from ...research.free_records.box import cli
from ...research.tie_code.study import Q
from ..local_energy import binding, branch

GAPS = (38, 103, 255, 285)
SOURCE = (1, 2, 3, 5, 4, 1, 2, 3, 5, 4)
NOISE = 1e-5


def cone(info, start, width):
    lo, hi = 0, width - 1
    rows = []
    for layer in info["layers"] + info["layers"][:1]:
        k = sorted(j - start for j in layer if lo - 1 <= j - start <= hi)
        if lo - 1 in k:
            lo -= 1
        if hi in k:
            hi += 1
        rows.append(k)
    return rows, lo, hi


@cache
def gate(change):
    # Factor out each input word's electric phase. Only the active cut changes.
    h = RATE * np.array([[1, -1], [-1, 1]]) + np.diag([0, change / PHASE_DENOMINATOR])
    return tuple(map(complex, expm(-1j * h)[:, 0]))


def trial(info, d):
    start = 347 - d
    left, lo, hi = cone(info, start, 6)
    right, low, high = cone(info, 353, 4)
    assert -2 <= lo and hi <= 7 and low >= -1 and high <= 5
    coords = [*range(start - 2, start + 8), *range(352, 359)]
    lengths = np.diff(coords).tolist()
    initial = (0, 0) + SOURCE[:6] + (0, 0, 0) + SOURCE[6:] + (0, 0)
    assert len(initial) == len(coords)
    v = {initial: 1.0}
    bank = {}
    for count, (a, b) in enumerate(zip(left, right, strict=True), 1):
        # Use the actual spacings between occupied windows at every step.
        z = {}
        for w, h in v.items():
            field = cost = 0
            for x, size in zip(w[:-1], lengths, strict=True):
                field += Q[x]
                cost += size * field**2
            assert field + Q[w[-1]] == 0
            z[w] = h * exp(-1j * cost / PHASE_DENOMINATOR)
        for k in [*(j + 2 for j in a), *(j + 11 for j in b)]:
            assert lengths[k] == 1
            u = defaultdict(complex)
            for w, h in z.items():
                if w[k] == w[k + 1]:
                    u[w] += h
                    continue
                f = sum(Q[y] for y in w[:k])
                x, y = Q[w[k]], Q[w[k + 1]]
                stay, move = gate((f + y) ** 2 - (f + x) ** 2)
                u[w] += h * stay
                u[w[:k] + w[k : k + 2][::-1] + w[k + 2 :]] += h * move
            z = u
        v = z
        if count in (1, 6, 7, 8):
            assert abs(sum(abs(t) ** 2 for t in v.values()) - 1) < 1e-11
            bank[count] = v
    return left, bank


def correction(g, chi):
    d = chi / 2
    w = hypot(g, d)
    s = sin(w) / w
    p = (g * s) ** 2
    a = exp(-1j * (g + d)) * (cos(w) + 1j * d * s)
    return p, 1 - p + p * a


def read(mounted=False):
    info = binding.apparatus(mounted)
    cal = branch.read(mounted)
    chi, g = cal["chi"], cal["g"]
    p, c = correction(g, chi)
    enabled = [
        d
        for d in range(12, 330)
        if cone(info, 347 - d, 6)[0][:7] == cone(info, 309, 6)[0][:7]
    ]
    assert enabled == list(GAPS)
    base, ref = trial(info, GAPS[0])
    cases = []
    for d in GAPS[1:]:
        left, sample = trial(info, d)
        extra = d == 255
        assert left[:7] == base[:7] and left[7] == ([-2] if extra else []) + base[7]
        leaked = sum(abs(a) ** 2 for w, a in sample[7].items() if w[1])
        assert abs(leaked - p) < 1e-12
        n = d - GAPS[0]
        values = {}
        for t, v in sample.items():
            z = sum(ref[t].get(w, 0).conjugate() * x for w, x in v.items())
            factor = c if extra and t == 8 else 1
            assert abs(z - exp(-1j * t * n * chi) * factor) < 1e-11
            values[t] = z
        first = -phase(values[1]) / n
        end = -phase(values[7] / values[6]) / n
        raw = -phase(values[8] / values[7]) / n
        clean = -phase(values[8] / values[7] / (c if extra else 1)) / n
        np.testing.assert_allclose([first, end, clean], chi, rtol=0, atol=1e-12)
        if d == 103:
            pilot = first
        err = asin(2 * sqrt(2) * NOISE)
        allowance = (err / n + err / 65) / (pilot - err / 65)
        estimates = [first / pilot, end / pilot, raw / pilot, clean / pilot]
        cases.append(
            dict(
                gap=d,
                delta=n,
                edge_population=leaked,
                quadratures={
                    str(t): [(1 + v.real) / 2, (1 + v.imag) / 2]
                    for t, v in values.items()
                },
                visibility8=abs(values[8]),
                relative=estimates,
                first_allowance=allowance,
            )
        )
    # The 113 setting is a synthetic breakpoint fixed by the earlier gap comparison.
    threshold = 113
    injection = 0.01
    last = GAPS[-1] - GAPS[0]
    lever = GAPS[-1] - threshold
    moved = cases[-1]["quadratures"]["1"]
    z = complex(*(2 * x - 1 for x in moved)) * exp(-1j * injection * chi * lever)
    recovered = -phase(z) / (last * pilot)
    limit = cases[-1]["first_allowance"] * last / lever
    assert (
        abs(recovered - 1 - injection * lever / last) < 1e-12 and injection > 2 * limit
    )
    return dict(
        level202=info["manifest_sha256"],
        level1=cal["manifest"],
        reference=GAPS[0],
        left_launches=[info["sites"][347 - d : 353 - d] for d in GAPS],
        right=info["sites"][353:357],
        left_schedule=base,
        right_schedule=cone(info, 353, 4)[0],
        left_extra_on_255_at_eight=-2,
        calibrated=pilot,
        extra_factor=[c.real, c.imag],
        rows=cases,
        error=NOISE,
        control=dict(
            threshold=threshold,
            added=injection,
            measured=recovered,
            conditional_bound=limit,
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
