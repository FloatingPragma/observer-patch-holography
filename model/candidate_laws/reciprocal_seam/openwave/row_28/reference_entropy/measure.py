"""A signed held-return comparison of the opening before the exchange."""

from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from mpmath import iv
import numpy as np

from model.candidate_laws.reciprocal_seam.coupled import joint_structure as j

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUN = RS / "runs/level202-r7904"
CHARTS = (30, 31)
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
COUNTS = "17135e41b16c4c1e487a5e20d908e338a5a8750f6c06f2a6ce6bf181f7325765"


def counts():
    assert sha256((RUN / "manifest.json").read_bytes()).hexdigest() == MANIFEST
    manifest = json.loads((RUN / "manifest.json").read_bytes())
    summary = json.loads((RUN / "signed-detector-summary.json").read_bytes())
    source = RUN / "signed-detector-counts.npz"
    assert sha256(source.read_bytes()).hexdigest() == summary["bin_sha256"] == COUNTS
    raw = manifest["files"]["level202-r7904/material/rows.u8"]
    assert raw["sha256"] == summary["rows_sha256"]
    assert summary["release"] == manifest["release"] == "20261203-electric-seams-v1"
    with np.load(source) as archive:
        held = archive["held"]
    assert np.flatnonzero(held[..., 0].sum(axis=(1, 2))).tolist() == list(CHARTS)
    data = held[list(CHARTS)]
    assert int(data[..., 0].sum()) == summary["held_signed_trials"]
    assert np.all(
        (0 <= data[..., 2]) & (data[..., 2] <= data[..., 0]) & (data[..., 0] > 0)
    )
    return data, summary


def coordinates(projector):
    """Expand P+a I_colour modulo identity in the 24 terminal blades."""
    sqrt3 = j.Z**5 + j.Z**-5
    a = (7 - sqrt3) / (3 + sqrt3)
    assert (1 + a) * sqrt3 + 3 * a == j.FIELD(7)
    b = j.direct_sum(projector, j.matrix([[0, 0], [0, 0]])).to_list()
    for k in range(5):
        b[k][k] += (a if k < 3 else j.FIELD.zero) - (3 * a + 1) / 5
    weights = [sum((b[k][k] for k in range(n + 1)), j.FIELD.zero) for n in range(4)]
    for x, y in combinations(range(5), 2):
        weights.extend(((b[x][y] + b[y][x]) / 2, (b[x][y] - b[y][x]) / (2 * j.I)))
    return weights


@cache
def witness():
    """Check the two charts and all three frame moments in Q(zeta_60)."""
    table = RS / "coupled/gauge/atomic-rechart.json"
    charts = json.loads(table.read_bytes())["port_maps_and_native_word_witnesses"]
    generators, opposite = j.turns()
    maps = []
    for chart in CHARTS:
        u, v, perm = j.chart_pair(chart, charts, generators, opposite)
        assert sorted(perm) == list(range(12))
        for k, p in enumerate(perm):
            assert v * j.pulse(generators[k], 5) * u == j.pulse(generators[p], 5)
        maps.append(perm)
    assert maps[0] == maps[1]
    projectors = [generators[p] for p in maps[0]]
    colour = [sum(p.to_list(), []) for p, q in projectors]
    weak = [[q.to_list()[i][i] for i in (0, 1)] for p, q in projectors]
    for i, col in enumerate(zip(*colour, strict=True)):
        assert sum(col, j.FIELD.zero) == j.FIELD(4 if i % 4 == 0 else 0)
        for diag in zip(*weak, strict=True):
            assert sum(diag, j.FIELD.zero) == j.FIELD(6)
            assert sum(
                (a * b for a, b in zip(col, diag, strict=True)), j.FIELD.zero
            ) == j.FIELD(2 if i % 4 == 0 else 0)
    return maps[0], [coordinates(p) for p, q in projectors]


def real(value):
    """All blade weights are real. Evaluate the real part by cyclotomic powers."""
    return sum(
        (
            iv.mpf(int(q.numerator)) * iv.cos(k * iv.pi / 30) / int(q.denominator)
            for k, q in enumerate(reversed(value.to_list()))
        ),
        iv.mpf(0),
    )


def statistic(data, weights):
    total = int(data[..., 0].sum())
    score = variance = iv.mpf(0)
    for y in data:
        # Each chart has its own common opening. Weight its full 12-port
        # contrast by its overall count, never by the count of a given sign.
        mass = iv.mpf(int(y[..., 0].sum())) / total
        for k, coeff in enumerate(weights):
            for b, value in enumerate(coeff):
                if not value:
                    continue
                w = mass * real(value) / 12
                for sign, index in ((1, 2 * k), (-1, 2 * k + 1)):
                    n, _, hits = map(int, y[index, b])
                    score += sign * w * hits / n
                    variance += w * w / n
    return score, variance


def enclose(value):
    from math import floor, ceil

    n = 10**9
    lo = floor(float(value.a) * n) - 1
    hi = ceil(float(value.b) * n) + 1
    assert (iv.mpf(lo) / n).b < value.a and value.b < (iv.mpf(hi) / n).a
    return [lo, hi]


def record():
    iv.dps = 42
    y, summary = counts()
    perm, weights = witness()
    score, v = statistic(y, weights)
    pad = iv.sqrt(v * iv.ln(100) / 2)
    fidelity = (score - pad) * 5 / 2
    assert fidelity.a > iv.mpf("0.96").b
    # D(rho_stock || I/5) <= 6(1-sqrt(F)). Check the endpoint
    # derivative used to majorize x log x in the analytic proof.
    assert (6 * (iv.sqrt(5) - 1) - 2 * iv.sqrt(5) * iv.ln(5)).a > 0
    deficit = 6 * (1 - iv.sqrt(fidelity))
    pair_max = -fidelity * iv.ln(fidelity) - (1 - fidelity) * iv.ln((1 - fidelity) / 24)
    return dict(
        release=summary["release"],
        manifest_sha256=MANIFEST,
        counts_sha256=COUNTS,
        rows_sha256=summary["rows_sha256"],
        corrected_port_order=list(perm),
        trials={
            str(c): int(block[..., 0].sum()) for c, block in zip(CHARTS, y, strict=True)
        },
        units="outward intervals in billionths; lower limits use the left endpoint",
        score=enclose(score),
        squared_ranges=enclose(v),
        one_sided_99_pad=enclose(pad),
        pair_entropy_upper_nats=enclose(pair_max),
        lower_limits=dict(
            entropy_gap_nats=enclose(iv.ln(5) - deficit - pair_max),
            opening_fidelity=enclose(fidelity),
            stock_entropy_nats=enclose(iv.ln(5) - deficit),
            within_blocks_nats=enclose(iv.ln(5) - iv.ln(2) - deficit),
            mean_log_dimension_nats=enclose(iv.ln(2) + 2 * iv.ln(iv.mpf(3) / 2) / 5),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
