"""Pulse action bounds and distinct scalar energies at fixed phase responses and fixed active means."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import comb

import sympy as sy

from .rail_caps import ACTIVE, HERE, digest, drift, encode, ordered, qc, qr, qw
from .rail_collar import rail_flux, rail_glue
from .rail_harmonic import inv
from .rail_layers import positive
from .rail_radiation import CHARTS, apparatus, profile


def bound(lags):
    m = len(lags) - 1
    coef = [
        sy.Rational(2 * (-1) ** (j + 1) * comb(2 * m, m - j), j * comb(2 * m, m))
        for j in range(1, m + 1)
    ]
    return sum(
        (a * k for a, k in zip(coef, lags[1:], strict=True)), sy.zeros(lags[1].rows)
    )


def circulation(cap):
    """Add the registered exterior from q_conserved to AD only. Close three layers at both ends."""
    edges = list(map(tuple, cap["ordered_edges"]))
    g = rail_flux.Chart(rail_glue.inputs()[3])
    for d in edges:
        g.face(*d)
        g.face(*d[::-1])
    face = g.face(1597177748, 1597177751)
    for _ in range(3):
        for i in range(len(g.area)):
            for a, b in g.boundary[i]:
                g.face(b, a)
    e = defaultdict(F)
    p, h, s, ids = qr.apparatus()
    held = qw.fields(p.chart, h, s, ids, "held")
    altered = held[0].copy()
    for d in g.boundary[face]:
        qr.fb.add(e, d, 1)
        qr.fb.add(altered, d, 1)
    assert all(
        sum(qc.pieces(p.chart, (trial, [F()] * len(p.chart.area)))) == 174
        for trial in [*held, altered]
    )
    z = [F()] * len(g.area)
    out = []
    for _ in range(8):
        out.append([e[d] for d in edges])
        e, z = qr.fb.step(g, (e, z))
    means = sy.Matrix(out)
    assert means[:2, :].is_zero_matrix and means[2, 12] == 0 and means[2, 0] != 0
    return means


def displacements(cap, full, extra):
    """Fix the four-word mean on each common background before varying the AD exterior."""
    J = ordered(full, ACTIVE)
    data = cap["closure_comparison"]
    assert data["backgrounds"] == list(qw.LOOPS)

    def column(z):
        return z[:, list(ACTIVE)].reshape(72, 1)

    raw = sy.Matrix.hstack(
        *[column(drift(full, list(map(F, t["AB_CD"])))) for t in data["observations"]]
    )
    common = raw * sy.ones(4, 1) / 4
    target = (raw - common * sy.ones(1, 4)).row_join(raw[:, 0] + column(extra) - common)
    alpha = inv(J) * target
    assert J * alpha == target
    assert alpha[:, 0] == -alpha[:, 3] and alpha[:, 1] == -alpha[:, 2]
    return alpha


def norms(alpha, lags):
    """Primary and dual coefficients in each null slot. Equal-slot cross energy vanishes by parity."""
    a = alpha.reshape(8, 9)
    b = sy.zeros(15, 9)
    for k, M in enumerate(lags[1:], 1):
        b[k : k + 8, :] += a * M.T
    return a.T * a, b.T * b


def simple(x):
    a = sy.expand(x)
    return a


def energies(G, blocks, h):
    a, b = G
    first = second = sy.S.Zero
    for (L, W, _), (m, d) in zip(blocks, profile(h), strict=True):
        first += m * sy.trace(L * a) / 2
        second += d * sy.trace(W * b)
    return simple(first), simple(second)


def contrasts(c):
    ad, ac, bd, bc = c
    return [simple((ac + bd - ad - bc) / 2), simple(ad - bc), simple(ac - bd)]


def value(x):
    return str(sy.N(x, 13))


def make():
    cap, full, lags, P, blocks = apparatus()
    B = bound(lags)
    pivots = positive(B - sy.Rational(10689, 10000) * lags[1])
    assert P.T * B * P == bound(full)
    extra = circulation(cap)
    alpha = displacements(cap, full, extra)
    gram = [norms(alpha[:, i], lags) for i in range(5)]
    result = {}
    for name, h in CHARTS.items():
        values = [energies(q, blocks, h) for q in gram]
        settings = {}
        for scale in [1, 2]:
            e = [simple(a * scale**2 + b / scale**2) for a, b in values]
            fixed = contrasts(e[:4])
            varied = contrasts([e[4], *e[1:4]])
            assert fixed[1:] == [0, 0] and varied[1] != 0 and varied[2] == 0
            assert simple(varied[0] - fixed[0] + varied[1] / 2) == 0
            settings[str(scale)] = {
                "common_TAB": list(map(value, fixed)),
                "AD_exterior_TAB": list(map(value, varied)),
                "common_words_plus_changed_AD": list(map(value, e)),
            }
        assert settings["1"]["common_TAB"] != settings["2"]["common_TAB"]
        result[name] = settings
    return {
        "scope": "2a. Positive paired phase cost per field interval. Separate conditional scalar energy of active mean displacements only. No price on central charges or hidden modes. Common covariance.",
        "source": cap["source"],
        "inputs": {
            f: digest(HERE / f) for f in ("rail_caps.json", "rail_radiation.json")
        },
        "phase_matrix_lower": encode(B),
        "positive_pivots_above_1.0689": list(map(str, pivots)),
        "phase_ratio_lower": {
            tag: str(x / y)
            for tag, x, y in zip(
                cap["instruments"],
                bound(full).diagonal(),
                full[1].diagonal(),
                strict=True,
            )
        },
        "common_backgrounds": list(qw.LOOPS),
        "weighted_average_reference": "Four words with equal weights before the extra exterior. Fixed under weight changes.",
        "AD_exterior_difference": encode(extra),
        "scalar_mean_energy": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
