"""Native prior intervention, spatial conditional entropy, and exterior information."""

import math
import numpy as np
from scipy.stats import beta
from measure import (
    SCHEDULE,
    SQUARE,
    DIRECTION,
    addresses,
    register,
    weight,
    random_screens,
    verify_result,
)
from model.candidate_laws.mamenas_visser import candidate as law

N_REF = 2**36
N_OUT = 2**34
N_SHARP = 2**28
N_MIXED = 2**34
EPS = 1 / 32
NODES = (0, 5, 7, 1)
# 64 interior probabilities, 64 exterior response probabilities and 16 exterior word marginals.
ALPHA_CAL = 0.003 / 144


def bounds(k, n):
    return np.array(
        [
            0 if k == 0 else beta.ppf(ALPHA_CAL / 2, k, n - k + 1),
            1 if k == n else beta.ppf(1 - ALPHA_CAL / 2, k + 1, n - k),
        ]
    )


def simulate(prior, n, rng):
    counts = rng.multinomial(n, prior.ravel() / prior.sum())
    banks = random_screens(rng, SCHEDULE, addresses(4), NODES, counts)
    result = np.stack([banks[w].reshape(3, 3, 3, 3).sum(axis=3) for w in range(16)])
    assert result.sum() == n
    return result


def law_terms():
    labels = addresses(4)
    total = []
    ext = []
    inside = []
    for w in range(16):
        fs, _ = register(SCHEDULE, w)
        total.append(weight(NODES, labels, fs).reshape((3,) * 4).mean(axis=-1))
        ext.append(weight(NODES, labels, fs[2:]).reshape((3,) * 4).mean(axis=-1))
        inside.append(weight(NODES, labels, fs[:2]).reshape((3,) * 4)[:, :, :, 0])
    lik = np.stack(total)
    np.testing.assert_allclose(lik.sum(axis=0), 1.0, atol=8e-16, rtol=0)
    word = lik.mean(axis=(1, 2, 3))
    ext_base = word / word.reshape(4, 4).sum(axis=0)[np.arange(16) % 4]
    ref = lik / lik.sum(axis=(1, 2, 3))[:, None, None, None]
    entropy = -np.log(ref, where=ref > 0, out=np.zeros_like(ref))
    logext = np.log(np.stack(ext) / ext_base[:, None, None, None])
    inside = np.stack(inside)
    inside = np.log(inside, where=inside > 0, out=np.zeros_like(inside))
    return lik, entropy, logext, inside


def sharp_estimator(held, values, envelopes):
    q = DIRECTION
    frequencies = held / N_SHARP
    point = float(q @ (frequencies * values).sum(axis=1))
    sampling = math.sqrt(
        math.log(2 / 0.001) / 2 / N_SHARP * np.sum((q * np.ptp(values, axis=1)) ** 2)
    )
    calibration = float(
        abs(q)
        @ np.max(
            np.maximum(values - envelopes[:, :, 0], envelopes[:, :, 1] - values), axis=1
        )
    )
    return dict(
        value=point,
        simultaneous_99=[
            point - sampling - calibration,
            point + sampling + calibration,
        ],
        calibration_allowance=calibration,
        held_allowance=sampling,
    )


def readback():
    errors = []
    for w in range(16):
        _, fr = register(SCHEDULE, w)
        for site in NODES:
            for k in range(3):
                rho = np.zeros((6, 6))
                rho[k, k] = 1.0
                for j, edge in enumerate(SCHEDULE):
                    if site in edge:
                        rho = law.channel(
                            law.seam_kraus(edge, math.sqrt(2) if w & (1 << j) else 0),
                            rho,
                        )
                for j in range(3):
                    eff = np.zeros((6, 6))
                    eff[:3, :3] = np.outer(fr[site][:, j], fr[site][:, j])
                    errors.append(abs(law.probability(rho, eff) - int(j == k)))
    assert max(errors) < 4e-15
    return max(errors)


def run():
    rng = np.random.default_rng(27000031)
    uniform = np.full((3,) * 4, 1 / 81)
    ref = simulate(uniform, N_REF, rng)
    word = ref.sum(axis=(1, 2, 3))
    tcounts = word.reshape(4, 4).sum(axis=0)
    like, entropy, ext, inside = law_terms()
    sharp = [(2, b, c) for b, c in SQUARE]
    analytic = {
        name: float(
            sum(
                q * (like[:, a, b, c] * f[:, a, b, c]).sum()
                for (a, b, c), q in zip(sharp, DIRECTION)
            )
        )
        for name, f in (
            ("bulk", entropy),
            ("exterior", ext),
            ("inside_log_likelihood", inside),
        )
    }
    np.testing.assert_allclose(
        analytic["bulk"] + analytic["exterior"], 0.0, atol=1e-15, rtol=0
    )
    assert abs(analytic["inside_log_likelihood"]) < 1e-15
    held_bulk = []
    held_outer = []
    cal_b = []
    cal_e = []
    bank_e = []
    delta = np.zeros((3,) * 4)
    for (_, b, c), q in zip(sharp, DIRECTION):
        delta[2, b, c, :] = q / 3
        source = np.zeros_like(uniform)
        source[2, b, c, :] = 1 / 3
        held_bulk.append(simulate(source, N_SHARP, rng).sum(axis=(1, 2, 3)))
        held_outer.append(simulate(source, N_SHARP, rng).sum(axis=(1, 2, 3)))
        source_labels = np.column_stack(
            [np.zeros(3, int), np.full(3, b), np.full(3, c), np.arange(3)]
        )
        outside = {}
        for u in range(4):
            outside.update(
                random_screens(
                    rng,
                    SCHEDULE,
                    source_labels,
                    NODES,
                    rng.multinomial(N_OUT, [1 / 3] * 3),
                    u,
                    skip=2,
                )
            )
        b_read = []
        e_read = []
        for w in range(16):
            rc = ref[w, 2, b, c]
            out = int(outside[w].sum())
            bp = bounds(rc, word[w])
            z = bounds(out, N_OUT)
            z0 = bounds(word[w], tcounts[w % 4])
            b_read.append([-math.log(rc / word[w]), -math.log(bp[1]), -math.log(bp[0])])
            e_read.append(
                [
                    math.log(out / N_OUT / (word[w] / tcounts[w % 4])),
                    math.log(z[0] / z0[1]),
                    math.log(z[1] / z0[0]),
                ]
            )
        cal_b.append(b_read)
        cal_e.append(e_read)
        bank_e.append([int(outside[w].sum()) for w in range(16)])
    cal_b, cal_e = np.array(cal_b), np.array(cal_e)
    bulk = sharp_estimator(np.array(held_bulk), cal_b[:, :, 0], cal_b[:, :, 1:])
    exterior = sharp_estimator(np.array(held_outer), cal_e[:, :, 0], cal_e[:, :, 1:])
    assert bulk["simultaneous_99"][0] > 0 and exterior["simultaneous_99"][1] < 0
    for v, target in ((bulk, analytic["bulk"]), (exterior, analytic["exterior"])):
        assert v["simultaneous_99"][0] < target < v["simultaneous_99"][1]
    mixed = [simulate(uniform + sign * EPS * delta, N_MIXED, rng) for sign in (-1, 1)]
    d = (mixed[1] - mixed[0]) / (2 * EPS * N_MIXED)
    prospective = {}
    for name, f in (("bulk", entropy), ("exterior", ext)):
        point = float(np.sum(d * f))
        # Mixture endpoint difference is exactly linear for a frozen score.
        width = (
            np.ptp(f[like > 0]) * math.sqrt(math.log(2 / 0.001) / N_MIXED) / (2 * EPS)
        )
        assert abs(point - analytic[name]) < width
        prospective[name] = dict(
            value=point, known_reference_99=[point - width, point + width]
        )
    prefix_shift = (
        (delta[:, :, :, 0][None, ...] * 3 * like)
        .sum(axis=(1, 2, 3))
        .reshape(4, 4)
        .sum(axis=0)
    )
    np.testing.assert_allclose(prefix_shift, 0.0, atol=1e-15)
    return dict(
        seed=27000031,
        input_perturbation=EPS,
        analytic_slopes=analytic,
        empirical_reference_bulk=bulk,
        empirical_reference_exterior=exterior,
        unconditional_mixture=prospective,
        reference_trials=N_REF,
        exterior_trials_per_prefix_pair=N_OUT,
        held_sharp_per_source=N_SHARP,
        held_mixture_per_source=N_MIXED,
        sharp_order=sharp,
        reference_interior_counts=ref.tolist(),
        external_counts=bank_e,
        held_bulk_words=np.array(held_bulk).tolist(),
        held_exterior_words=np.array(held_outer).tolist(),
        mixture_interior_counts=[c.tolist() for c in mixed],
        readback_max_error=readback(),
    )


if __name__ == "__main__":
    verify_result("all-histories.json", run(), 10)
    print("Verified prospective spatial entropy test on all repair histories.")
