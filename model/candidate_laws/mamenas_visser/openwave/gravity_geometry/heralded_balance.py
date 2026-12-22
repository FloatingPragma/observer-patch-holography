"""Measure modular response and entropy compensation on one native-heralded material."""

import math
import numpy as np
from common import result
from native_spectra import COORDS, instruments
from overlap import TURN, score
from model.candidate_laws.mamenas_visser import candidate as law

N = 2**22
SPECTRAL = 2**27
EPS = 1 / 8
HWEIGHT = np.array([math.comb(4, h) / 16 for h in range(5)])
PAIRS = [(a, b) for a in range(3) for b in range(3) if a != b]


def cyclic(a, b):
    return (b - a) % 3 == 1


def source(t):
    return np.array([(0.5 - t if cyclic(a, b) else 0.5 + t) / 3 for a, b in PAIRS])


def terminal_readers():
    projectors = [np.outer(v, v) for v in np.eye(6)[:3]]
    swap_minus = np.array(
        [[(1 - law.probability(p, q)) / 2 for q in projectors] for p in projectors]
    )
    np.testing.assert_array_equal(swap_minus, (1 - np.eye(3)) / 2)
    read = np.zeros((16, 3, 3))
    ops = [law.seam_kraus((0, 1), s) for s in (0.0, math.sqrt(2))]
    for w in range(16):
        # The measured initial herald actuates. Subsequent bits are public.
        settings = [1] + [(w >> k) & 1 for k in range(4)]
        frame = np.linalg.matrix_power(TURN[0], sum(settings))
        effects = [np.zeros((6, 6)) for _ in range(3)]
        for k, e in enumerate(effects):
            e[:3, :3] = np.outer(frame[:, k], frame[:, k])
        for i, rho in enumerate(projectors):
            for setting in settings:
                rho = law.channel(ops[setting], rho)
            read[w, i] = [law.probability(rho, e) for e in effects]
    np.testing.assert_allclose(
        read, np.broadcast_to(np.eye(3), read.shape), atol=1e-14, rtol=0
    )
    return read


def direct(t, rng, detection_rng, read):
    # Draw a complete actual enrollment history including failed trials.
    # Aligned pure preparations cannot return a negative inter-port SWAP.
    drawn = rng.multinomial(N, np.ones(9) / 9).reshape(3, 3)
    herald = rng.binomial(drawn, 0.5)
    np.fill_diagonal(herald, 0)
    accepted = np.zeros((3, 3), dtype=int)
    for a, b in PAIRS:
        # At zero perturbation enroll every herald. A common thinning at t=0
        # would give the same conditional distribution, with lower precision.
        p = 1.0 if not t else (0.5 - t if cyclic(a, b) else 0.5 + t)
        accepted[a, b] = rng.binomial(herald[a, b], p)
    words = np.stack(
        [rng.multinomial(accepted[a, b], np.ones(16) / 16) for a, b in PAIRS]
    )
    detected = np.zeros((16, 3, 3), dtype=int)
    for i, (a, b) in enumerate(PAIRS):
        for w, n in enumerate(words[i]):
            probs = np.outer(read[w, a], read[w, b]).clip(0)
            detected[w] += detection_rng.multinomial(
                n, probs.ravel() / probs.sum()
            ).reshape(3, 3)
    coarse = np.zeros((2, 2), int)
    support = np.zeros_like(coarse)
    for a, b in np.ndindex(3, 3):
        coarse[int(a != 0), int(b != 1)] += detected[:, a, b].sum()
        support[int(a != 0), int(b != 1)] += np.count_nonzero(detected[:, a, b])
    return dict(
        source_draws=drawn.tolist(),
        negative_heralds=herald.tolist(),
        enrolled_by_unlike_pair_and_word=words.tolist(),
        terminal_detections_by_word=detected.tolist(),
        coarse_counts=coarse.tolist(),
        supported_fine_records=support.tolist(),
    )


def weights(effect, measure):
    rows = np.array([[e[1, i, j].real for i, j in COORDS] for e in measure])
    c = np.linalg.solve(rows.T, [effect[i, j] for i, j in COORDS])
    np.testing.assert_allclose(
        np.einsum("i,ijk->jk", c, measure[:, 1]), effect, atol=3e-14
    )
    unit = np.zeros(6)
    unit[0] = 1
    return np.stack([c, unit - c])


def spectral(t, rng, la, lb):
    out = np.zeros((5, 6, 6, 3, 3), int)
    for h in range(5):
        r = np.linalg.matrix_power(TURN[0], 1 + h)
        input_p = source(t)
        matrix = np.zeros((6, 6, 3, 3))
        for (a, b), w in zip(PAIRS, input_p):
            pa = np.einsum("i,stij,j->st", r[:, a], la, r[:, a]).real
            pb = np.einsum("i,stij,j->st", r[:, b], lb, r[:, b]).real
            matrix += w * np.einsum("ia,jb->ijab", pa, pb)
        # Enroll the given h on independent cohorts for each native pair of settings.
        for ij in np.ndindex(6, 6):
            p = matrix[ij].ravel().clip(0)
            out[(h, *ij)] = rng.multinomial(SPECTRAL, p / p.sum()).reshape(3, 3)
    return out


def run():
    rng = np.random.default_rng(190621)
    detection_rng = np.random.default_rng(190622)
    readers = terminal_readers()
    banks = [direct(t, rng, detection_rng, readers) for t in (0.0, -EPS, EPS)]
    mult = np.array(banks[0]["supported_fine_records"])
    np.testing.assert_array_equal(mult, [[16, 16], [16, 48]])
    R = mult / mult.sum()
    L = score(R)
    entropy = -np.log(R)
    outside = np.log(mult)
    delta = np.array([[-1, 1], [1, -1]]) / 3
    slope = math.log(3) / 3
    for meter, expected in ((L, slope), (entropy, slope), (outside, -slope)):
        np.testing.assert_allclose(np.sum(delta * meter), expected, atol=1e-15)
    held = [np.array(b["coarse_counts"]) for b in banks[1:]]
    d = (held[1] / held[1].sum() - held[0] / held[0].sum()) / (2 * EPS)
    stats = {}
    for name, meter in (
        ("connected", L),
        ("entropy", entropy),
        ("complement", outside),
    ):
        # Conditional on the observed sample sizes from the independent enrollments.
        hw = (
            np.ptp(meter)
            * math.sqrt(0.5 * math.log(2 * 4 / 0.01) * sum(1 / x.sum() for x in held))
            / (2 * EPS)
        )
        mean = (d * meter).sum()
        stats[name] = dict(reading=mean, simultaneous_99=[mean - hw, mean + hw])
    np.testing.assert_allclose((d * (entropy + outside)).sum(), 0, atol=2e-14)
    la, _ = instruments(0, 0)
    lb, _ = instruments(1, 0)
    sp = [spectral(t, rng, la, lb) for t in (-EPS, EPS)]
    difference = (sp[1] - sp[0])[:, :, :, 1, 1] / (SPECTRAL * 2 * EPS)
    forecast = 0.0
    squared = 0.0
    for h, w in enumerate(HWEIGHT):
        r = np.linalg.matrix_power(TURN[0], 1 + h)
        ca = weights(np.outer(r[:, 0], r[:, 0]), la)
        cb = weights(np.outer(r[:, 1], r[:, 1]), lb)
        coef = w * np.einsum("ij,ia,jb->ab", L, ca, cb)
        coef[0, 0] = 0
        forecast += (coef * difference[h]).sum()
        squared += (coef * coef).sum()
    width = math.sqrt(math.log(2 * 4 / 0.01) * squared / SPECTRAL) / (2 * EPS)
    stats["paired_native_spectral_forecast"] = dict(
        reading=forecast, simultaneous_99=[forecast - width, forecast + width]
    )
    for name, info in stats.items():
        lo, hi = info["simultaneous_99"]
        assert lo <= (-slope if name == "complement" else slope) <= hi
    reference_source = np.array(banks[0]["source_draws"])
    unfiltered = np.array(
        [
            [reference_source[0, 1], reference_source[0, [0, 2]].sum()],
            [reference_source[[1, 2], 1].sum(), reference_source[1:][:, [0, 2]].sum()],
        ]
    )
    product = np.outer([1 / 3, 2 / 3], [1 / 3, 2 / 3])
    assert abs(unfiltered / unfiltered.sum() - product).max() < 0.0015
    # Matched-rate random enrollment from a separate stock preserves the product law.
    independent_control = rng.multinomial(N, product.ravel()).reshape(2, 2)
    independent_control = rng.binomial(independent_control, 1 / 3)
    assert abs(independent_control / independent_control.sum() - product).max() < 0.002
    # Counts before enrolling are the same source's independent-record control.
    # Full projector mean from known registered frames is label-independent per site.
    # The complete single-port material distribution is uniform on each side, for all t.
    for t in (0.0, -EPS, EPS):
        for endpoint in (0, 1):
            np.testing.assert_allclose(
                np.bincount([p[endpoint] for p in PAIRS], source(t)), np.ones(3) / 3
            )
    return dict(
        seed=190621,
        terminal_detector_seed=190622,
        trials_per_direct_arm=N,
        shots_per_conditional_spectral_bank=SPECTRAL,
        perturbations=[0.0, -EPS, EPS],
        support_pair_order=PAIRS,
        four_bookings_after_herald=True,
        reference=R.tolist(),
        support=mult.tolist(),
        primary_herald_rotation_included=True,
        reference_mutual_information=float(np.sum(R * np.log(R / product))),
        unfiltered_coarse=unfiltered.tolist(),
        matched_rate_random_enrollment=independent_control.tolist(),
        analytic_connected_entropy_slope=slope,
        analytic_complement_slope=-slope,
        measured=stats,
        direct=banks,
        signed_spectral_counts_by_arm_word_count_setting_pair=[s.tolist() for s in sp],
    )


if __name__ == "__main__":
    result("heralded-balance", run())
