"""First variations of the shell and an exactly matched native material transfer."""

import argparse
from fractions import Fraction as Q
import itertools
import json
import math

import numpy as np
from scipy.linalg import block_diag
from scipy.stats import beta

from shell import AXES, HERE, NATIVE_EDGES, carrier, law, measures, solve
from run_shell import timings

SEED = 261129261
S, B, STEP = Q(1, 4), Q(1, 4), Q(1, 32)
MATCH = Q(31, 192)
N = 2**29
UNIT_RISK = 0.01 / 512


def scalar_geometry(lengths):
    v, _, f, _ = solve({e: r * r for e, r in lengths.items()}, False)
    a, vol, support = measures(v, f)
    assert min(support.values()) > 0
    return np.array([a, vol])


def transitivity():
    group = carrier.automorphisms(NATIVE_EDGES)
    orbit = {tuple(sorted((g[0], g[1]))) for g in group}
    assert orbit == set(NATIVE_EDGES)
    base = {e: 1.25 for e in NATIVE_EDGES}
    a, v = scalar_geometry(base)
    predicted = np.array([2 * a, 3 * v]) / (30 * 1.25)
    step = 1e-4
    got = {}
    for e in NATIVE_EDGES:
        plus = scalar_geometry({**base, e: 1.25 + step})
        minus = scalar_geometry({**base, e: 1.25 - step})
        got[str(e)] = ((plus - minus) / (2 * step)).tolist()
    err = np.max(np.abs(np.array(list(got.values())) - predicted), axis=0)
    assert max(err) < 1e-7
    return dict(
        automorphisms=len(group),
        edges=len(orbit),
        dilation_prediction=predicted.tolist(),
        finite_difference_step=step,
        edge_gradients=got,
        max_error=err.tolist(),
    )


def material(i, s, b, direction=None):
    n = AXES[i] if direction is None else direction
    small = (1 - float(b)) * np.outer(n, n) + float(b) * np.eye(3) / 3
    return block_diag(float(s) * small, (1 - float(s)) * small)


def admixture(s):
    k = s * S + (1 - s) * (1 - S)
    return 1 - (Q(1, 3) - MATCH / k) / (Q(2, 15) * (1 - B))


def readout_basis(n):
    trial = np.eye(3)[np.argmin(abs(n))]
    y = trial - trial.dot(n) * n
    y /= np.linalg.norm(y)
    base = np.stack([n, y, np.cross(n, y)], axis=1)
    big = block_diag(base, base)
    return [np.outer(c, c) for c in big.T]


def lens(stocks):
    return {
        e: 1 / (1 - law.probability(stocks[e[0]], stocks[e[1]])) for e in NATIVE_EDGES
    }


def uncertain_entropy(counts):
    total = sum(counts)
    p = counts / total

    def entropy_term(x):
        return -x * math.log(x) if x > 0 else 0.0

    low = high = 0.0
    for k in counts:
        lower = beta.ppf(UNIT_RISK / 2, k, total - k + 1) if k else 0.0
        h = beta.ppf(1 - UNIT_RISK / 2, k + 1, total - k) if k < total else 1.0
        vals = [entropy_term(lower), entropy_term(h)]
        low += min(vals)
        high += max(vals + ([1 / math.e] if lower <= 1 / math.e <= h else []))
    return -p @ np.log(p), [low, high]


def measured_materials(rng, s, b):
    stocks = [material(i, S, B) if i else material(i, s, b) for i in range(12)]
    lengths = lens(stocks)
    angle = math.sqrt(2)
    e = (0, 1)
    # This observer gates its own feedback on the raw AB sign. The full mixed
    # native three-bank setting is measured in ../boundary_transmission.
    word_table = []
    raw_spin = {}
    fixed = readout_basis(AXES[0])
    for bits in itertools.product((0, 1), repeat=4):
        co = 1.0
        a, c = stocks[:2]
        probes = fixed.copy()
        for bit in bits:
            p = (1 - law.probability(a, c)) / 2
            co *= p if bit else 1 - p
            ops = law.seam_kraus(e, angle if bit else 0.0)
            a = law.channel(ops, a)
            c = law.channel(ops, c)
            probes = [law.channel(ops, m) for m in probes]
        q = np.array([law.probability(a, m) for m in probes])
        assert np.min(q) > 0
        theoretical = [
            float(w) * float(value)
            for w in [s, 1 - s]
            for value in [1 - 2 * b / 3, b / 3, b / 3]
        ]
        np.testing.assert_allclose(q, theoretical, atol=3e-14, rtol=0)
        word_table.append(co * q)
        if bits in ((0, 0, 0, 0), (1, 1, 1, 1)):
            raw_spin[str(bits)] = float(law.probability(a, fixed[0]))
    pinched = stocks[0].copy()
    for _ in range(4):
        pinched = law.channel(law.SECTORS, pinched)
    control = float(law.probability(pinched, fixed[0]))
    assert abs(control - raw_spin[str((0, 0, 0, 0))]) < 1e-13
    assert abs(control - raw_spin[str((1, 1, 1, 1))]) > 1e-4
    word_table = np.array(word_table)
    assert abs(word_table.sum() - 1) < 1e-13
    counts = rng.multinomial(N, word_table.ravel()).reshape(-1, 6)
    h, band = uncertain_entropy(counts.sum(axis=0))
    return dict(
        first_sector=str(s),
        triplet_admixture=str(b),
        lengths={str(e): d for e, d in lengths.items()},
        analytic_area_volume=scalar_geometry(lengths).tolist(),
        clock_counts={str(e): timings(rng, 1 / (2 * d)) for e, d in lengths.items()},
        ab_feedback_word_by_six_terminal=counts.tolist(),
        raw_ab_word_law=word_table.sum(axis=1).tolist(),
        complete_spectral_entropy=float(h),
        entropy_interval=band,
        fixed_lab_spin=raw_spin,
        semigroup_control_all_gates_pinched_fixed_spin=control,
    )


def angular_tilt():
    tangent = AXES[1] - (AXES[0] @ AXES[1]) * AXES[0]
    tangent /= np.linalg.norm(tangent)

    def lengths(t):
        stocks = [
            material(
                i,
                0,
                0,
                np.cos(t) * AXES[0] + np.sin(t) * tangent if i == 0 else AXES[i],
            )
            for i in range(12)
        ]
        return lens(stocks)

    h = 1e-4
    lo, hi = lengths(-h), lengths(h)
    observed = np.array([(hi[e] - lo[e]) / (2 * h) for e in NATIVE_EDGES])
    predicted = np.array(
        [
            2
            * (AXES[0] @ AXES[j])
            * (tangent @ AXES[j])
            / (1 - (AXES[0] @ AXES[j]) ** 2) ** 2
            if i == 0
            else 0
            for i, j in NATIVE_EDGES
        ]
    )
    np.testing.assert_allclose(observed, predicted, rtol=0, atol=1e-7)
    g = (scalar_geometry(hi) - scalar_geometry(lo)) / (2 * h)
    assert max(abs(g)) < 1e-6 and max(abs(observed)) > 0.5
    return dict(
        range_slope_prediction=predicted.tolist(),
        range_slope_measurement=observed.tolist(),
        geometry_slopes=g.tolist(),
    )


def sector_control():
    """Vary the sector label of one linearly polarized port at an isotropic reference."""
    rng = np.random.default_rng(SEED + 1)
    rows = {}
    for offset in (-STEP, 0, STEP):
        s = S + offset
        stocks = [material(i, S if i else s, 0) for i in range(12)]
        lengths = lens(stocks)
        hits = int(rng.binomial(N, law.probability(stocks[0], law.FIRST_SECTOR)))
        clock = timings(rng, 1 / (2 * lengths[(0, 1)]))
        assert clock["interval"][0] < lengths[(0, 1)] < clock["interval"][1]
        rows[str(offset)] = dict(
            first_sector=s.numerator / s.denominator,
            first_sector_clicks=hits,
            trials=N,
            estimated_local_sector_entropy=math.log(N)
            - (hits * math.log(hits) + (N - hits) * math.log(N - hits)) / N,
            area_volume=scalar_geometry(lengths).tolist(),
            source_seam_clock=clock,
            neighbor_range=lengths[(0, 1)],
        )
    lo = rows[str(-STEP)]
    hi = rows[str(STEP)]
    assert (
        hi["source_seam_clock"]["interval"][1] < lo["source_seam_clock"]["interval"][0]
    )
    assert hi["estimated_local_sector_entropy"] > lo["estimated_local_sector_entropy"]
    assert all(x < y for x, y in zip(hi["area_volume"], lo["area_volume"]))
    return rows


def ordinary_modular_score(rng):
    def distribution(t):
        w = S + t
        b = admixture(w)
        return np.array(
            [
                float(k * value)
                for k in (w, 1 - w)
                for value in (1 - 2 * b / 3, b / 3, b / 3)
            ]
        )

    def acquire(t):
        stock = material(0, S + t, admixture(S + t))
        probes = readout_basis(AXES[0])
        # All words give these same six transported-frame probabilities.
        # The sixteen raw-AB schedules are checked separately on each arm.
        for setting in (math.sqrt(2), 0.0):
            ops = law.seam_kraus((0, 1), setting)
            stock = law.channel(ops, stock)
            probes = [law.channel(ops, probe) for probe in probes]
        p = np.array([law.probability(stock, probe) for probe in probes])
        np.testing.assert_allclose(p, distribution(t), atol=1e-14, rtol=0)
        counts = rng.multinomial(N, p / p.sum())
        bands = [
            [
                beta.ppf(UNIT_RISK / 2, k, N - k + 1),
                beta.ppf(1 - UNIT_RISK / 2, k + 1, N - k),
            ]
            for k in counts
        ]
        return counts.tolist(), np.array(bands)

    base = distribution(0)
    np.testing.assert_allclose(
        base, np.array([10, 1, 1, 30, 3, 3]) / 48, atol=1e-15, rtol=0
    )
    cal, br = acquire(0)
    measured = -np.log(np.array(cal) / N)
    score_lo, score_hi = -np.log(br[:, 1]), -np.log(br[:, 0])
    exact = -np.log(base)
    held = {}
    for t in (-STEP, Q(0), STEP):
        counts, band = acquire(t)
        p = distribution(t)
        exact_mean = p @ exact
        entropy = -p @ np.log(p)
        loss = p @ np.log(p / base)
        assert abs((exact_mean - entropy) - loss) < 1e-14
        held[str(t)] = dict(
            counts=counts,
            frequency_bounds=band.tolist(),
            measured_mean_score=np.dot(counts, measured) / N,
            exact_mean_score=exact_mean,
            exact_spectral_entropy=entropy,
            relative_entropy=loss,
        )
    lo, hi = held[str(-STEP)], held[str(STEP)]
    delta_lo = (
        np.array(hi["frequency_bounds"])[:, 0] - np.array(lo["frequency_bounds"])[:, 1]
    )
    delta_hi = (
        np.array(hi["frequency_bounds"])[:, 1] - np.array(lo["frequency_bounds"])[:, 0]
    )
    choices = [
        delta_lo * score_lo,
        delta_lo * score_hi,
        delta_hi * score_lo,
        delta_hi * score_hi,
    ]
    scale = 2 * float(STEP)
    ci = [np.min(choices, axis=0).sum() / scale, np.max(choices, axis=0).sum() / scale]
    eu = (hi["exact_mean_score"] - lo["exact_mean_score"]) / scale
    assert ci[0] < eu < ci[1]
    return dict(
        reference_counts=cal,
        calibrated_scores=measured.tolist(),
        reference_multiplicities=[10, 1, 1, 30, 3, 3],
        held_arms=held,
        exact_secant=eu,
        observed_secant=(hi["measured_mean_score"] - lo["measured_mean_score"]) / scale,
        simultaneous_99_secant=ci,
        exact_tangent=math.log(3) + (62 / 45) * math.log(10),
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    rng = np.random.default_rng(SEED)
    trans = transitivity()
    tilt = angular_tilt()
    assert admixture(S) == B
    panels = {}
    for t in (-STEP, Q(0), STEP):
        s = S + t
        b = admixture(s)
        assert (s * S + (1 - s) * (1 - S)) * (
            Q(1, 3) - Q(2, 15) * (1 - b) * (1 - B)
        ) == MATCH
        panels["matched_" + str(t)] = measured_materials(rng, s, b)
        if t:
            panels["sector_only_" + str(t)] = measured_materials(rng, s, B)
            panels["admixture_only_" + str(t)] = measured_materials(rng, S, b)
    names = ["matched_" + str(t) for t in (-STEP, Q(0), STEP)]
    exact_l = float(1 / (1 - MATCH))
    for name in names:
        p = panels[name]
        for row in p["clock_counts"].values():
            assert row["interval"][0] < exact_l < row["interval"][1]
        np.testing.assert_allclose(
            list(p["lengths"].values()), exact_l, atol=2e-15, rtol=0
        )
    raw = [panels[t]["entropy_interval"] for t in names]
    slope = (
        panels[names[2]]["complete_spectral_entropy"]
        - panels[names[0]]["complete_spectral_entropy"]
    ) / (2 * float(STEP))
    finite = [
        (raw[2][0] - raw[0][1]) / (2 * float(STEP)),
        (raw[2][1] - raw[0][0]) / (2 * float(STEP)),
    ]

    def ent(s, b):
        spec = [
            float(w) * float(v)
            for w in (s, 1 - s)
            for v in (1 - 2 * b / 3, b / 3, b / 3)
        ]
        return -np.dot(spec, np.log(spec))

    exact_secant = (
        ent(S + STEP, admixture(S + STEP)) - ent(S - STEP, admixture(S - STEP))
    ) / (2 * float(STEP))
    assert finite[0] < exact_secant < finite[1] and finite[0] > 0
    for arm in ("sector_only_", "admixture_only_"):
        p, m = (
            panels[arm + str(t)]["clock_counts"]["(0, 1)"]["interval"]
            for t in (STEP, -STEP)
        )
        assert p[1] < m[0] or m[1] < p[0]
    for key in names[1:]:
        np.testing.assert_allclose(
            panels[key]["raw_ab_word_law"],
            panels[names[0]]["raw_ab_word_law"],
            atol=3e-15,
            rtol=0,
        )
    acquisition = dict(
        seed=SEED,
        transitivity=trans,
        pure_tilt=tilt,
        panels=panels,
        ordinary_modular_score=ordinary_modular_score(rng),
        pure_line_sector_control=sector_control(),
        baseline_overlap=str(MATCH),
        exact_station_0_length=str(1 / (1 - MATCH)),
        area_volume_fixed=panels[names[1]]["analytic_area_volume"],
        differential_admixture=str(Q(31, 15)),
        complete_entropy_tangent=math.log(3) + (62 / 45) * math.log(10),
        exact_finite_entropy_secant=exact_secant,
        observed_finite_entropy_secant=slope,
        simultaneous_99_secant=finite,
        all_sixteen_raw_ab_word_probabilities_invariant=True,
    )
    target = HERE / "first-variation.json"
    if opts.write:
        target.write_text(json.dumps(acquisition, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(target.read_bytes()) == acquisition
    print(
        "Verified all 30 independent edge gradients, complete material register and matched cross-bank clocks."
    )
    print(
        {
            k: acquisition[k]
            for k in [
                "complete_entropy_tangent",
                "exact_finite_entropy_secant",
                "observed_finite_entropy_secant",
                "simultaneous_99_secant",
                "area_volume_fixed",
            ]
        }
    )


if __name__ == "__main__":
    main()
