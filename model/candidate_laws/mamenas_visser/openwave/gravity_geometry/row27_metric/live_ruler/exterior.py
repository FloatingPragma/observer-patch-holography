"""Decode a fixed-marginal regional source from complete words at exterior port 1."""

import argparse
from itertools import product
import json
import math

import numpy as np
from scipy.linalg import qr
from scipy.special import xlogy
import native

PROBES = ((0, 1), (1, 5), (1, 7))
# These schedule/word pairs were selected by pivoting the ordinary response
# matrix before sampling any held bank. Freeze them across BLAS tie breaks.
REGISTERED_WORDS = (
    ((2, 1), (0, 0)),
    ((2, 2), (0, 0)),
    ((0, 0), (0, 0)),
    ((1, 2), (1, 1)),
    ((1, 0), (1, 0)),
    ((2, 0), (1, 1)),
    ((0, 1), (1, 1)),
    ((2, 1), (1, 0)),
    ((0, 2), (1, 1)),
    ((0, 0), (1, 1)),
    ((2, 0), (0, 0)),
    ((1, 1), (0, 0)),
)
EPSILON = 1 / 32
BANK = 2**48
ALPHA = 0.01 / 8192


def kernels(sequence):
    words = list(product((0, 1), repeat=len(sequence)))
    tables = np.zeros((len(words), 81))
    for base, pre in enumerate(native.FRAMES):
        branches = [(pre, native.KERNEL[base])]
        for k in sequence:
            edge = PROBES[k]
            a, b = edge
            turn = native.law.seam_kraus(edge, math.sqrt(2))[0][:3, :3].real
            left = native.LABELS[:, native.NODES.index(a)]
            right = native.LABELS[:, native.NODES.index(b)]
            next_branches = []
            for frames, freq in branches:
                gram = (frames[a].T @ frames[b])[left, right]
                minus = (1 - gram**2) / 2
                moved = frames.copy()
                moved[a] = turn @ frames[a]
                moved[b] = turn @ frames[b]
                next_branches += [(frames, freq * (1 - minus)), (moved, freq * minus)]
            branches = next_branches
        for j, (_, freq) in enumerate(branches):
            tables[j] += freq
    reduced = np.clip(tables.reshape(len(words), 27, 3).mean(axis=-1), 0, 1)
    np.testing.assert_allclose(reduced.sum(axis=0), 1.0, atol=3e-14, rtol=0)
    return words, reduced


def collection():
    coeff = native.basis()
    target = native.scores()[0] @ coeff
    addresses, rows, stats = [], [], {}
    for depth in (1, 2, 3):
        for seq in product(range(3), repeat=depth):
            words, observed = kernels(seq)
            for w, row in zip(words, observed, strict=True):
                addresses.append([list(seq), list(w)])
                rows.append(row)
        reduced = np.array(rows) @ coeff
        rank = np.linalg.matrix_rank(reduced, tol=1e-10)
        # Project the entropy onto all rows up through the specified depth.
        c = np.linalg.lstsq(reduced.T, target, rcond=1e-11)[0]
        residual = target - c @ reduced
        stats[str(depth)] = dict(
            protocols=sum(3**k for k in range(1, depth + 1)),
            rows=len(rows),
            numerical_rank=int(rank),
            singular_values=np.linalg.svd(reduced, compute_uv=False).tolist(),
            entropy_residual_l2=float(np.linalg.norm(residual)),
        )
    return addresses, np.array(rows), target, stats


def run():
    addr, popular, target, stats = collection()
    basis = native.basis()
    reduced = popular @ basis
    # Pivot the measured response alone: the entropy contrasts are held back.
    smallest = next(r["rows"] for r in stats.values() if r["numerical_rank"] == 12)
    independent = qr(reduced[:smallest].T, pivoting=True, mode="economic")[2][:12]
    assert np.linalg.matrix_rank(reduced[independent], tol=1e-10) == 12
    idx = [addr.index([list(seq), list(word)]) for seq, word in REGISTERED_WORDS]
    assert max(idx) < smallest
    design = reduced[idx]
    coeff = np.linalg.solve(design.T, target)
    np.testing.assert_allclose(coeff @ design, target, rtol=0, atol=4e-14)
    rng = np.random.default_rng(202611297626)
    calibration_n = 2**50
    cond_counts = rng.binomial(calibration_n, popular[idx])
    cond_est = cond_counts / calibration_n
    cond_err = math.sqrt(math.log(2 / ALPHA) / (2 * calibration_n))
    measured = cond_est @ basis
    inverse_bound = float(np.linalg.norm(np.linalg.inv(measured), ord=np.inf))
    defect = inverse_bound * np.sum(abs(basis)) * cond_err
    assert defect < 1
    lik = native.KERNEL.reshape(16, 27, 3).mean(axis=-1)
    # Separate calibration cohorts commit X first and then all four native marks.
    word_counts = np.stack(
        [rng.multinomial(calibration_n, v / v.sum()) for v in lik.T]
    ).T
    cond = word_counts / calibration_n
    lower = np.maximum(0.0, cond - cond_err)
    upper = np.minimum(1.0, cond + cond_err)
    # Exact boundary upper interval for a zero count; use the stable expm1 form.
    upper[word_counts == 0] = -math.expm1(math.log(ALPHA / 2) / calibration_n)
    lower[word_counts == calibration_n] = math.exp(math.log(ALPHA / 2) / calibration_n)
    assert np.all(lower <= lik + 2e-14) and np.all(upper >= lik - 2e-14)
    # Enclose -p log p even for unobserved/impossible words. Include its turning point.
    el, eu = -xlogy(lower, lower), -xlogy(upper, upper)
    lo_score = np.minimum(el, eu)
    hi_score = np.where(
        (lower <= 1 / math.e) & (upper >= 1 / math.e), 1 / math.e, np.maximum(el, eu)
    )
    ll, lu = np.log(lower.sum(axis=1))[:, None], np.log(upper.sum(axis=1))[:, None]
    prods = np.stack([v * w for v in (lower, upper) for w in (ll, lu)])
    slow = (lo_score + prods.min(axis=0)).sum(axis=0)
    shigh = (hi_score + prods.max(axis=0)).sum(axis=0)
    score = native.source_to_score(cond)
    assert np.all(slow <= score) and np.all(score <= shigh)
    coeff_observed = np.linalg.solve(measured.T, score @ basis)
    residual_bound = np.maximum(shigh - score, score - slow) @ abs(basis) + np.abs(
        coeff_observed
    ).sum() * cond_err * np.abs(basis).sum(axis=0)
    assert np.all(abs(coeff_observed @ design - target) <= residual_bound)
    reference = np.ones(27) / 27
    reference_hat = cond_est @ reference

    def entropy(p, channel):
        joint = channel * p
        return float(
            (-xlogy(joint, joint) + joint * np.log(joint.sum(axis=1))[:, None]).sum()
        )

    from experiment import null_witness

    blind, _, _ = null_witness(native.single())
    vectors = [native.designated(), blind]
    for _ in range(4):
        original = basis @ rng.normal(size=12)
        vectors.append(original / np.abs(original).sum())
    radius = math.sqrt(math.log(2 / ALPHA) / (2 * BANK))
    halfwidth = np.abs(coeff_observed).sum() * radius / EPSILON
    cal_report = dict(
        trials=calibration_n,
        exterior_counts=cond_counts.tolist(),
        ordinary_word_counts=word_counts.tolist(),
        measured_decoder=coeff_observed.tolist(),
        inverse_infinity_norm=inverse_bound,
        ordinary_invertibility_defect=defect,
        contrast_error_by_coordinate=residual_bound.tolist(),
    )
    out = []
    for q in vectors:
        assert min(1 / 27 - EPSILON * abs(q)) > 0
        counts = [
            rng.binomial(BANK, np.array(popular[idx] @ (1 / 27 + t * q)))
            for t in (-EPSILON, EPSILON)
        ]
        estimate = float(
            coeff_observed @ (counts[1] - counts[0]) / (BANK * 2 * EPSILON)
        )
        coordinates = q.reshape(3, 3, 3)[:, :2, :2].ravel()
        width = halfwidth + float(residual_bound @ abs(coordinates))
        predicted = []
        for t, bin_counts in zip((-EPSILON, EPSILON), counts, strict=True):
            qhat = np.linalg.solve(measured, bin_counts / BANK - reference_hat)
            reconstructed = reference + basis @ qhat
            actual = reference + t * q
            assert reconstructed.min() > 0
            # Yhat is calibrated on each X. A probability vector has one-norm one.
            # Both the exterior conditional error and the held frequency error enter.
            bound = (
                0.5
                * float(np.abs(basis @ np.linalg.inv(measured)).sum())
                * (radius + cond_err)
            )
            tv = float(np.abs(reconstructed - actual).sum() / 2)
            assert tv <= bound < 0.1
            # Each of the sixteen calibrated channel entries per source is
            # within cond_err. Combine this with the source-TV band, then
            # bound H(X,W)-H(W) by the two finite-alphabet entropy bounds.
            joint_tv = bound + 8 * cond_err
            binary = -joint_tv * math.log(joint_tv) - (1 - joint_tv) * math.log1p(
                -joint_tv
            )
            entropy_error = 2 * binary + joint_tv * (
                math.log(16 * 27 - 1) + math.log(16 - 1)
            )
            inferred = entropy(reconstructed, cond)
            truth = entropy(actual, lik)
            assert abs(inferred - truth) <= entropy_error
            predicted.append(
                dict(
                    reconstructed=reconstructed.tolist(),
                    actual_tv_error=tv,
                    upper_tv_error=bound,
                    inferred_conditional_entropy=inferred,
                    conditional_entropy_99=[
                        inferred - entropy_error,
                        inferred + entropy_error,
                    ],
                    actual_conditional_entropy=truth,
                )
            )
        expected = float(native.scores()[0] @ q)
        assert abs(estimate - expected) <= width
        out.append(
            dict(
                tangent=q.tolist(),
                counts=[v.tolist() for v in counts],
                implied=float(estimate),
                expected=expected,
                joint_99_interval=[estimate - width, estimate + width],
                finite_arm_inversion=predicted,
            )
        )
    return native.source.portable(
        dict(
            studies=stats,
            probability_bank=BANK,
            measured_words=[addr[i] for i in idx],
            coefficients=coeff.tolist(),
            numerical_determinant=float(np.linalg.det(design)),
            residual_norm=float(np.linalg.norm(coeff @ design - target)),
            row_orders=list(PROBES),
            calibration=cal_report,
            records=out,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    data = run()
    file = native.HERE / "exterior.json"
    if cli.parse_args().write:
        file.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(file.read_text()) == data
    print(
        "Verified the exterior entropy decoder with independently sampled native words."
    )
