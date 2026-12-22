"""A physical two-port Gibbs calibration and a native, seam-supported cap remainder."""

import math

import numpy as np

from workspace import HERE, RER, digest, result
from work import clock, dot_negative, signed_axis, turn
from model.candidate_laws.mamenas_visser import candidate as law

EDGE = (0, 1)
CROSS = ((0, 10), (1, 8))
LABELS = np.array([(0, 1), (0, 2), (1, 1), (1, 2)])
ENERGY = LABELS.sum(axis=1) - 2
COINCIDENCE = (LABELS[:, 0] == LABELS[:, 1]).astype(float)
PRIOR = np.array([4, 2, 2, 1]) / 9
TANGENT = np.array([1, -1, -1, 1])
EPS = 1 / 24
N_REF = 2**28
N_HELD = 2**29
N_PREP = 2**26
N_LITERAL = 2**17
L2 = math.log(2)
SEED = 190127033
# A simultaneous Hoeffding allowance for 1,000 individual bounded means.
UNIT = math.sqrt(math.log(2 * 1000 / 0.005) / 2)
GAMMA, _, _, MODES = signed_axis(EDGE)


def preparation(rng, lower):
    drawn = rng.multinomial(N_PREP, [0.5, 0.5])
    minus = np.array(
        [
            rng.binomial(m, dot_negative(MODES[:, lower + j], MODES[:, lower]))
            for j, m in enumerate(drawn)
        ]
    )
    accepted = drawn - minus
    p = accepted[0] / accepted.sum()
    dp = UNIT / math.sqrt(accepted.sum())

    def ratio(f):
        return math.log(f / (1 - f))

    return dict(
        attempted=drawn.tolist(),
        rejected_minus=minus.tolist(),
        accepted_lines=accepted.tolist(),
        log_odds=ratio(p),
        odds_99=[ratio(p - dp), ratio(p + dp)],
    )


def joint(rng, prior, n, size, control=False):
    """Use live physical sign probabilities for each source, retaining every path."""
    stock = rng.multinomial(size, prior)
    counts = stock[:, None]
    p = np.array([dot_negative(MODES[:, a], MODES[:, b]) for a, b in LABELS])
    np.testing.assert_allclose(p, (1 - COINCIDENCE) / 2, atol=8e-16)
    if control:
        p = np.full(4, 7 / 18)
    for _ in range(n):
        minus = rng.binomial(counts, p[:, None])
        counts = np.concatenate([counts - minus, minus], axis=1)
    return counts


def outside(rng, prior):
    """Only exterior repair signs against the shared middle line enter the estimate."""
    stock = rng.multinomial(N_HELD, prior)
    per_pair = []
    for m, ab in zip(stock, LABELS, strict=True):
        p = [dot_negative(MODES[:, k], MODES[:, 1]) for k in ab]
        law4 = np.outer([1 - p[0], p[0]], [1 - p[1], p[1]])
        per_pair.append(rng.multinomial(m, law4.ravel()))
    counts = np.array(per_pair).sum(axis=0)
    est = counts @ np.array([1, -1, -1, 1]) / N_HELD
    return counts.tolist(), float(est)


def interval_subtract(left, right):
    return [left[0] - right[1], left[1] - right[0]]


def estimate_reference(counts, odds):
    """Uniform 99% coverage for every supported raw score and bulk gauge."""
    m = counts.sum()
    err = UNIT / math.sqrt(m)
    loga = odds["log_odds"]
    logrange = np.array(odds["odds_99"])
    centers = np.zeros_like(counts, float)
    lower = np.zeros_like(counts, float)
    upper = np.zeros_like(counts, float)
    for i, j in zip(*np.nonzero(counts)):
        p = counts[i, j] / m
        centers[i, j] = -math.log(p) - ENERGY[i] * loga
        ordinary = np.sort(ENERGY[i] * logrange)
        lower[i, j] = -math.log(p + err) - ordinary[1]
        upper[i, j] = -math.log(p - err) - ordinary[0]
    # Freeze the gauge on just one registered neutral-energy ordinary calibration word.
    gauge = centers[1, 0]
    gb = [lower[1, 0], upper[1, 0]]
    mask = counts > 0
    shoulders = np.array(
        [mask[i] if i != 2 else np.zeros_like(mask[i]) for i in range(4)]
    )
    delta = centers[mask] - gauge
    return dict(
        raw_record_counts=counts.tolist(),
        gauge=gauge,
        gauge_99=gb,
        bulk_largest_abs=float(abs(centers[shoulders] - gauge).max()),
        bulk_largest_uncertainty=float(
            np.maximum(
                abs(upper[shoulders] - gb[0]), abs(lower[shoulders] - gb[1])
            ).max()
        ),
        centered_collar=centers[2, 0] - gauge,
        collar_99=interval_subtract([lower[2, 0], upper[2, 0]], gb),
        finite_supported=len(delta),
    )


def literal(rng):
    """Each active native gate is evaluated, including the actual source-local projectors."""
    # On both addressed ports prepare sector-one stocks and test the six-level native channel
    # on every ideal preparation, in every one of the four two-booking words.
    worst = 0.0
    for a in range(3):
        v = np.r_[MODES[:, a], np.zeros(3)]
        projector = np.outer(v, v.conj())
        for word in range(4):
            rho = projector
            for k in range(2):
                rho = law.channel(
                    law.seam_kraus(EDGE, math.sqrt(2) if word & (1 << k) else 0), rho
                )
            worst = max(worst, abs(law.probability(rho, projector) - 1))
    assert worst < 6e-15
    # Reproduce individual ordinary filters, two live events, terminal line readers,
    # and native SWAP signs at two disjoint exterior witnesses on freshly enrolled copies.
    labels = rng.integers(2, size=(N_LITERAL, 2)) + np.array([0, 1])
    overlap_ordinary = (
        abs(
            np.einsum(
                "ki,ki->i",
                MODES[:, labels[:, 0]].conj(),
                np.tile(MODES[:, 0, None], (1, N_LITERAL)),
            )
        )
        ** 2
    )
    overlap_second = (
        abs(
            np.einsum(
                "ki,ki->i",
                MODES[:, labels[:, 1]].conj(),
                np.tile(MODES[:, 1, None], (1, N_LITERAL)),
            )
        )
        ** 2
    )
    keep = (rng.random(N_LITERAL) > (1 - overlap_ordinary) / 2) & (
        rng.random(N_LITERAL) > (1 - overlap_second) / 2
    )
    kept = labels[keep]
    a, b = [MODES[:, v].T.copy() for v in kept.T]
    signs = []
    for _ in range(2):
        neg = (
            rng.random(len(kept))
            < (1 - abs(np.einsum("ij,ij->i", a.conj(), b)) ** 2) / 2
        )
        a[neg] = a[neg] @ turn(EDGE).T
        b[neg] = b[neg] @ turn(EDGE).T
        signs.append(neg)
    p = np.stack([abs(a @ MODES.conj()) ** 2, abs(b @ MODES.conj()) ** 2], axis=1)
    draws = (rng.random((len(kept), 2, 1)) > p.cumsum(axis=2)).sum(axis=2)
    assert np.array_equal(draws, kept)
    ext = []
    for states, edge in zip((a, b), CROSS, strict=True):
        # This native booking uses sacrificial SWAP stock. An enrolled exterior probe undergoes
        # the same logged turn. A local comparison at that station reads the exterior sign.
        assert edge in law.LABELLING
        ext.append(
            rng.random(len(kept)) < (1 - abs(states @ MODES[:, 1].conj()) ** 2) / 2
        )
    word = signs[0].astype(int) + 2 * signs[1]
    idx = kept[:, 0] * 2 + kept[:, 1] - 1
    table = np.bincount(idx * 4 + word, minlength=16).reshape(4, 4)
    ext_index = ext[0].astype(int) * 2 + ext[1]
    counts = np.bincount(ext_index, minlength=4)
    return dict(
        attempts=N_LITERAL,
        eligible=int(keep.sum()),
        excluded=int((~keep).sum()),
        pair_words=table.tolist(),
        terminal_label_misses=int((draws != kept).sum()),
        exterior_counts=counts.tolist(),
        six_level_projector_max_error=worst,
    )


def ramsey(rng, beta_interval, trained_beta, held_population):
    """Predict held ordinary-phase counts without the second port's clock samples."""
    low, high = held_population["odds_99"]
    angle_bounds = np.array([low / beta_interval[1], high / beta_interval[0]])
    center = held_population["log_odds"] / trained_beta
    psi = (MODES[:, 1] + MODES[:, 2]) / math.sqrt(2)
    readers = [psi, (MODES[:, 1] - 1j * MODES[:, 2]) / math.sqrt(2)]
    results = []
    for m in (2, 5):
        final = np.linalg.matrix_power(turn(EDGE), m) @ psi
        true = np.array([abs(np.vdot(r, final)) ** 2 for r in readers])
        predicted = np.array(
            [(1 + math.cos(m * center)) / 2, (1 + math.sin(m * center)) / 2]
        )
        counts = rng.binomial(2**25, np.clip(true, 0, 1))
        radius = m / 2 * max(abs(angle_bounds - center)) + UNIT / math.sqrt(2**25)
        assert np.max(abs(counts / 2**25 - predicted)) < radius
        results.append(
            dict(
                appointments=m,
                per_analyzer=2**25,
                cosine_sine_hits=counts.tolist(),
                prediction=predicted.tolist(),
                per_probability_99_radius=radius,
            )
        )
    return results


def run():
    rng = np.random.default_rng(SEED)
    # Calibrations precede every held joint or exterior trial. Angle sign is fixed by the native rotation axis.
    ca, cb = clock(EDGE, rng), clock(EDGE, rng)
    oa, ob = preparation(rng, 0), preparation(rng, 1)
    temp = oa["log_odds"] / ca["angle"]
    range_b = [
        oa["odds_99"][0] / (ca["angle"] + ca["radius"]),
        oa["odds_99"][1] / (ca["angle"] - ca["radius"]),
    ]
    predicted_b = np.array(range_b) * [
        cb["angle"] - cb["radius"],
        cb["angle"] + cb["radius"],
    ]
    assert max(predicted_b[0], ob["odds_99"][0]) < min(predicted_b[1], ob["odds_99"][1])
    ref = [estimate_reference(joint(rng, PRIOR, n, N_REF), oa) for n in (1, 2)]
    for n, row in enumerate(ref, 1):
        assert row["collar_99"][0] < -n * L2 < row["collar_99"][1]
        assert row["bulk_largest_abs"] < 0.003
    # The calibration is frozen here. Test its contrasts in physical held mixtures.
    variations = {}
    for control in (False, True):
        observed = [
            joint(rng, PRIOR + s * EPS * TANGENT, 1, N_HELD, control) for s in (-1, 1)
        ]
        # Each joint count retains the public sign and both endpoint readings.
        fq = [x.sum(axis=1) / N_HELD for x in observed]
        dq = (fq[1] - fq[0]) / (2 * EPS)
        if control:
            positive = 1 - 7 / 18
            k = -np.log(PRIOR[:, None] * [positive, 1 - positive])
        else:
            f = np.array(ref[0]["raw_record_counts"]) / N_REF
            k = -np.log(f, where=f > 0, out=np.zeros_like(f))
        delta = (observed[1] - observed[0]) / (2 * EPS * N_HELD)
        kchange = float(np.sum(delta * k))
        hchange = float(dq @ ENERGY)
        eqchange = float(dq @ COINCIDENCE)
        wread = 2 * UNIT / math.sqrt(N_HELD) / (EPS)
        # Independent reference calibration and bounded score confirmations. Propagate
        # calibration only along the signed observed difference, not across the two totals.
        score_range = float(np.ptp(k[k > 0]))
        frac_error = UNIT / math.sqrt(N_REF)
        calibration_error = 0.0
        if not control:
            envelope = -np.log1p(-frac_error / f[f > 0])
            calibration_error = float(np.sum(abs(delta[f > 0]) * envelope))
            score_range = float(
                (k[f > 0] + envelope).max() - (k[f > 0] - envelope).min()
            )
        modular_width = (
            score_range * UNIT / (EPS * math.sqrt(N_HELD)) + calibration_error
        )
        assert abs(kchange - (0 if control else L2)) < modular_width
        exts = [outside(rng, PRIOR + s * EPS * TANGENT) for s in (-1, 1)]
        extchange = -L2 * (exts[1][1] - exts[0][1]) / (2 * EPS)
        width = wread * L2
        assert abs(extchange - L2) < width
        variations["independent_mark" if control else "native"] = dict(
            pair_word_banks=[x.tolist() for x in observed],
            rows_per_arm=N_HELD,
            measured_modular_change=kchange,
            modular_change_99=[kchange - modular_width, kchange + modular_width],
            estimated_ordinary_change_nats=temp * cb["angle"] * hchange,
            ordinary_line_slope=hchange,
            ordinary_line_99=[hchange - wread, hchange + wread],
            collar_from_terminal_lines=-L2 * eqchange,
            exterior_word_banks=[v[0] for v in exts],
            exterior_coincidence_slope=(exts[1][1] - exts[0][1]) / (2 * EPS),
            exterior_collar_slope_if_native=extchange,
            exterior_collar_99_if_native=[extchange - width, extchange + width],
        )
    ifcontrol = variations["independent_mark"]
    ifcontrol["native_functional_applied_to_sham"] = (
        "Same source occupancy change, but native log-odds coefficient is absent in this sham."
    )
    # Held sparse-vs-dense and recovery. A native ground/middle SWAP is the independent fair coin.
    held = joint(rng, PRIOR, 2, N_HELD)
    c = held[2].sum() / N_HELD
    outside_counts, pext = outside(rng, PRIOR)
    # One missing first sign at fixed known second sign and source lines. An arbitrary optimal
    # guess on unequal pairs ties a fair coin. Score both the deterministic and random strategies.
    ghost = np.array(
        [rng.binomial(held[i], (1 - COINCIDENCE[i]) / 2) for i in range(4)]
    )
    fair_errors = int(ghost[:, ::2].sum() + (held[:, 1::2] - ghost[:, 1::2]).sum())
    positive_errors = int(held[:, 1::2].sum())
    sparse = ref[0]["centered_collar"] - ref[1]["centered_collar"]
    dinterval = interval_subtract(ref[0]["collar_99"], ref[1]["collar_99"])
    pp = [pext - 2 * UNIT / math.sqrt(N_HELD), pext + 2 * UNIT / math.sqrt(N_HELD)]
    assert pp[0] < 2 / 9 < pp[1] and dinterval[0] < L2 < dinterval[1]
    shifts = dict(
        held_pair_reference_words=held.tolist(),
        exterior_counts=outside_counts,
        mean_delta_from_exterior=sparse * pext,
        mean_delta_99=[dinterval[0] * pp[0], dinterval[1] * pp[1]],
        exact_mean_delta=2 * L2 / 9,
        raw_entropy_difference_dense_minus_sparse=7 * L2 / 9,
        coincidence_from_held_interior=c,
        hidden_mark_recovery=dict(
            alternating_fair_guess_minus=ghost.tolist(),
            marginal_recovery_tv=0,
            witness_errors_fair=fair_errors,
            witness_errors_always_positive=positive_errors,
            rows=N_HELD,
            optimal_error=7 / 18,
            count_99=[
                fair_errors / N_HELD - UNIT / math.sqrt(N_HELD),
                fair_errors / N_HELD + UNIT / math.sqrt(N_HELD),
            ],
        ),
        omitted_digits=1,
    )
    # Separate, prospectively specified banks for actual booked phase-action fluctuations.
    fluctuation = {}
    for name, gradient in (
        ("ordinary", np.array([-1, 0, 1, 0])),
        ("fixed_inventories", TANGENT),
    ):
        action_banks = [
            joint(rng, PRIOR + d * EPS * gradient, 1, N_HELD) for d in (-1, 1)
        ]
        counts = [np.column_stack((x[:, 0], x[:, 1])) for x in action_banks]
        mu = np.array([x[:, 1] @ ENERGY / N_HELD for x in counts])
        second = np.array([x[:, 1] @ (ENERGY**2) / N_HELD for x in counts])
        both = np.array(
            [
                x.sum(axis=1) @ ((LABELS[:, 0] - 1) * (LABELS[:, 1] - 1)) / N_HELD
                for x in counts
            ]
        )

        def diff(values):
            return float((values[1] - values[0]) / (2 * EPS))

        mean_slope = diff(mu)
        square_slope = diff(second)
        covariance_slope = diff(both)
        # Under fixed inventories each endpoint mean, and the mean booked signed action,
        # are exactly constant, so second-moment differences give the variance derivative.
        cube = 2 * UNIT / (EPS * math.sqrt(N_HELD))
        half = cube / 2
        expected = float(gradient @ ((1 - COINCIDENCE) * ENERGY / 2))
        expected_sq = float(gradient @ ((1 - COINCIDENCE) * ENERGY**2 / 2))
        assert (
            abs(mean_slope - expected) < cube and abs(square_slope - expected_sq) < half
        )
        fluctuation[name] = dict(
            rows_per_arm=N_HELD,
            counts=[x.tolist() for x in counts],
            mean_booked_action_line_units=mean_slope,
            mean_99=[mean_slope - cube, mean_slope + cube],
            second_moment_line_units=square_slope,
            second_moment_99=[square_slope - half, square_slope + half],
            endpoint_energy_product_line_units=covariance_slope,
            ordinary_clock_scaled_mean=cb["angle"] * mean_slope,
            ordinary_clock_scaled_second_moment=cb["angle"] ** 2 * square_slope,
            collar_prediction_nats_from_action_variance=L2 * square_slope
            if name == "fixed_inventories"
            else None,
            collar_prediction_99_nats=[
                L2 * (square_slope - half),
                L2 * (square_slope + half),
            ]
            if name == "fixed_inventories"
            else None,
        )
    recovery_rows = variations["native"]["pair_word_banks"]
    pgroup = [sum(sum(row[j]) for j in (0, 3)) / N_HELD for row in recovery_rows]
    minimax = (pgroup[1] - pgroup[0]) / 2
    source_recovery = dict(
        signed_arm_increasing_event=pgroup,
        minimax_population_tv=2 * EPS,
        count_witness_half_gap=minimax,
        half_gap_99=[
            minimax - UNIT / math.sqrt(N_HELD),
            minimax + UNIT / math.sqrt(N_HELD),
        ],
    )
    return dict(
        frozen_beta_held_ramsey=ramsey(rng, range_b, temp, ob),
        one_endpoint_recovery=source_recovery,
        native_law_sha256=digest(
            RER / "model/candidate_laws/mamenas_visser/candidate.py"
        ),
        source_protocol_sha256=digest(HERE / "CAP_PROTOCOL.md"),
        seed=SEED,
        band_lines=LABELS.tolist(),
        energy_gap=GAMMA,
        calibrations=dict(
            endpoint_clock_A=ca,
            endpoint_clock_B=cb,
            filter_A=oa,
            filter_B=ob,
            inverse_temperature=temp,
            inverse_temperature_99=range_b,
            held_B_log_odds_prediction=predicted_b.tolist(),
        ),
        reference=ref,
        action_fluctuations=fluctuation,
        held_variations=variations,
        endpoint_preserving_amplitude=EPS,
        dense_sparse=shifts,
        literal=literal(rng),
    )


if __name__ == "__main__":
    result("row19_overlap/spectral-cap", run())
