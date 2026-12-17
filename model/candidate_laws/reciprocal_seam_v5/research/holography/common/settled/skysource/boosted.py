"""Ordered common filters, a simultaneous spectral comparison and a separate signed survey."""

import argparse
import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..sky import sky, tangent
from ..skyboost import compare, double, filters
from . import paired

N = 1 << 29
SEED = 202612171255
Q = 0.5
R = 0.75
STEP = 0.125
CENTER = np.array([0.0, 0.0, R])
EFF = 0.25
close = paired.close


def apply(v, word):
    _, _, links = double.apparatus()
    for i in word:
        v = links[i] @ v
    return v


def effect(v):
    return v.conj().T @ v


def preparation():
    # Equal one-attempt launch efficiency even for transverse offsets.
    # For a known initial pole the checked diagonal gate is harmless.
    words = {"Z": filters.ROTATE_Z, "Y": filters.ROTATE_Z + "0", "X": "01h0011100h"}
    out = {}
    for axis, word in words.items():
        M, miss = compare.native(word, 2)
        close(effect(M), 0.5 * sky.EYE)
        close(effect(miss), 0.5 * sky.EYE)
        for i in (0, 1):
            v = sky.prepare(axis, 1 - 2 * i)[2:4]
            close(np.outer(M[:, i], M[:, i].conj()), 0.5 * np.outer(v, v.conj()))
        out[axis] = word
    channel = paired.channel

    def prepare_one(v, word):
        for s in word:
            if s == "h":
                v = v.copy()
                v[:, :, :, :, 1] = 0
            else:
                j = int(s) + 2
                v = channel.apply(v, (j, j + 1), 1)
        return v

    for i, j in paired.BASIS:
        for a, wa in words.items():
            v = prepare_one(channel.ket([0, 0, 1 - i, i, 0, 0, 1]), wa)
            close(np.vdot(v, v), 0.5)
            v = channel.apply(paired.wire(v, sky.ROUTE), (3, 6), 2)
            if j == 0:
                v = channel.apply(v, (2, 3), 2)
            for b, wb in words.items():
                y = prepare_one(v, wb)
                close(np.vdot(y, y), 0.25)
                col = np.array(
                    [y[(1 - s, s, 1 - t, t, 0, 0, 0)] for s, t in paired.BASIS]
                )
                pred = np.kron(
                    sky.prepare(a, 1 - 2 * i)[2:4], sky.prepare(b, 1 - 2 * j)[2:4]
                )
                close(abs(np.vdot(pred, col)), 0.5)
    return out


@cache
def simultaneous():
    sec = paired.channel.law.Sector(
        list(zip(sky.HOMES[:-1], sky.HOMES[1:], strict=True)),
        {h: 4 * int(i in (0, 2)) for i, h in enumerate(sky.HOMES)},
        [x[1] for x in sky.registration()["edges"]],
    )
    direct = expm(-1j * sec._generator([0, 2]))
    links = double.apparatus()[2]
    close(direct, np.exp(1j / 108) * links[2] @ links[0])
    return direct


def lines(v):
    # DB contains signal, AC probe. BA interleaves, then expose both
    # disjoint pairs once. The extra field phase is common.
    _, occ, _ = double.apparatus()
    word, yes, no = sky.analysis(2, "X")
    read, plus, minus = sky.analysis(0, "X")
    active = simultaneous() @ apply(v, (1, 1))
    question = apply(active, word)
    count = occ[:, 2:].sum(axis=1)
    results = np.zeros((2, 2, 4, 4), complex)
    results[0, 0] = effect(question[count != 1])
    for j in yes + no:
        proj = question * ((count == 1) & occ[:, j])[:, None]
        carry = tuple(i for i in range(j, 5) for _ in (0, 1))
        signs = apply(proj, carry + read)
        for k, slots in enumerate((plus, minus)):
            results[int(j in no), k] += effect(signs[occ[:, slots].any(axis=1)])
    return results.reshape(4, 4, 4)


@cache
def ordered(f):
    filters.certify(f)
    where, occ, links = double.apparatus()
    v = np.eye(len(occ), dtype=complex)[:, where]
    masks = []
    first_end = 0
    for start in (2, 0):
        for letter in f.code:
            if letter in "hj":
                rejected = occ[:, start + 2 + int(letter == "j")]
                masks.append(effect(v[rejected]))
                v[rejected] = 0
            else:
                v = links[start + int(letter)] @ v
        if start == 2:
            first_end = len(masks)
        v = apply(v, double.PARK if start == 2 else double.PARK[::-1])
    zero = np.zeros((4, 4), complex)
    K = f.target
    P = effect(K)
    close(sum(masks[:first_end], zero), np.kron(sky.EYE, sky.EYE - P))
    close(sum(masks[first_end:], zero), np.kron(sky.EYE - P, P))
    close(effect(v) + sum(masks, zero), np.eye(4))
    visits = 2 * (sum(x.isdigit() for x in f.code) + len(double.PARK))
    J = np.kron(K, K)
    close(v[where] * np.exp(1j * visits / 108), J)
    lines4 = lines(v)
    close(lines4, J.conj().T @ paired.spectrum() @ J)
    close(lines4[1] + lines4[2], float(f.gain) ** 2 * paired.SINGLET)
    # A separate angular bank parks AC before the DB sign read.
    parked = apply(v, double.PARK)
    angles = []
    for i, axis in enumerate("XYZ"):
        settings, plus, minus = sky.analysis(0, axis)
        read = apply(parked, settings)
        answer = np.stack(
            [effect(read[occ[:, bins].any(axis=1)]) for bins in (plus, minus)]
        )
        close(answer.sum(axis=0), effect(v))
        close(answer[0] - answer[1], np.kron(K @ sky.PAULI[i] @ K, P))
        angles.append(answer)
    return np.array(masks).reshape((-1, 4, 4)), lines4, np.array(angles)


def expectations(effects, pair):
    return np.einsum("...ij,ji->...", effects, pair).real


def observe(f, q, u, v):
    losses, signal, angles = ordered(f)
    pair = np.kron(paired.prep(u), paired.prep(v))
    active = q * EFF
    fails = np.r_[1 - q, q / 2, q / 4, active * expectations(losses, pair)]
    read = active * expectations(signal, pair)
    signed = active * expectations(angles, pair)
    close(read.sum() + fails.sum(), 1)
    close(signed.sum(axis=1) + fails.sum(), 1)
    assert min(np.r_[fails, read, signed.ravel()]) > -1e-12
    return tuple(np.maximum(w, 0) for w in (fails, read, signed))


def survey(f, q, u):
    # A symmetric two-input question preserves the coarse pass rate
    # to first order. Recover derivatives by an exact central difference.
    failures, _, base = observe(f, q, u, u)
    rate = base[0].sum()
    point = (base[:, 0] - base[:, 1]) / rate
    gradients = []
    leakage = []
    for v in np.eye(3) * STEP:
        fp, _, plus = observe(f, q, u + v, u - v)
        fm, _, minus = observe(f, q, u - v, u + v)
        deriv = (plus - minus) / (2 * STEP)
        close(deriv.sum(axis=1), 0)
        gradients.append((deriv[:, 0] - deriv[:, 1]) / rate)
        leakage.append((fp - fm) / (2 * STEP))
    J = np.array(gradients)
    coarse = rate * J @ np.linalg.inv(np.eye(3) - np.outer(point, point)) @ J.T
    leakage = np.array(leakage)
    visible = failures > 1e-12
    if (~visible).any():
        close(leakage[:, ~visible], 0)
    extra = (leakage[:, visible] / failures[visible]) @ leakage[:, visible].T
    gain = EFF * float(f.gain) ** 2
    predicted = q * gain * np.linalg.inv(np.eye(3) - np.outer(u, u))
    close(coarse, predicted)
    ratio = sqrt(np.linalg.det((coarse + extra)[:2, :2])) / sqrt(
        np.linalg.det(predicted[:2, :2])
    )
    return {
        "point": point.tolist(),
        "pair_pass": rate,
        "coarse_metric": coarse.tolist(),
        "with_failure_labels": (coarse + extra).tolist(),
        "transverse_area_ratio_with_failures": ratio,
    }


def delivery():
    # Every terminal branch can be read sharply after scoring. Every pair
    # of occupied seats reaches D,U, allowing U to be reused for R.
    channel = paired.channel
    edges = [(i, i + 1) for i in range(5)] + [(3, 6)]
    target = (0, 6)

    def ket(pair):
        return channel.ket([int(j in pair) for j in range(7)])

    paths = {target: []}
    waiting = [target]
    while waiting:
        a, b = waiting.pop(0)
        for i, (x, y) in enumerate(edges):
            old = tuple(sorted(y if j == x else x if j == y else j for j in (a, b)))
            if old not in paths:
                paths[old] = [i, *paths[a, b]]
                waiting.append(old)
    assert len(paths) == 21
    for p, path in paths.items():
        v = ket(p)
        for i in path:
            v = channel.apply(v, edges[i], 2, field=int(i == 4))
        close(abs(v), ket(target))
    code = tangent.apparatus()
    transcripts = [paired.report.send(tuple(map(int, f"{i:05b}"))) for i in range(20)]
    assert code["transcripts"] == transcripts[:19] and len(set(transcripts)) == 20
    assert all(w[1::2] == (0,) * 5 for w in transcripts)
    return {
        "R": code["receiver"],
        "words": transcripts,
        "sharp_pairs": len(paths),
        "max_swaps": max(map(len, paths.values())),
    }


@cache
def reciprocal(f):
    # A separate single Y signal, no spare. Gate success inferred before
    # any angular, line or entropy question on the pair.
    front, reject = compare.native(f.code, 2)
    back, loss = compare.native(f.back, 0)
    routed = sky.product(sky.ROUTE)[:2, 2:4] @ front
    raw = back @ routed
    gain = f.gain**2 / 16
    close(effect(reject) + effect(loss @ routed) + effect(raw), sky.EYE)
    close(raw, raw[0, 0] * sky.EYE)
    close(effect(raw), float(gain) * sky.EYE)
    return gain


def contrast(f, q, u):
    # Randomize the pilot parity, score a DB-only excitation by its
    # price +/-2k. The factor of two cancels the choice probability.
    a, b = [observe(f, q, u, s * u)[1] for s in (1, -1)]
    mu = float(reciprocal(f))
    w = (a[1] - b[1]) / mu
    close(w, -q * (u @ u))
    close(a[1:3], a[1])
    close(b[1:3], b[1])
    return {
        "one_order_k_over_gain": w,
        "two_orders_k_over_gain": (a[1:3] - b[1:3]).sum() / mu,
        "all_levels_k_over_gain": (a - b) @ np.array([0, 1, 1, 2]) / mu,
        "accepted_one_order_k": a[1] / a.sum() - b[1] / b.sum(),
        "parallel_pass_over_gain": a.sum() / mu,
    }


def answer(f, q, u, n):
    # Fixed pilot coins, no dependence on signal or preparation tag.
    # An odd sign pair reports the negative of its pilot sign.
    y = np.array([observe(f, q, u, s * n)[1][1:3].sum() / 2 for s in (-1, 1)])
    close(y, q * float(reciprocal(f)) * (1 + np.array([1, -1]) * (u @ n)) / 2)
    return y


@cache
def blank_probe(f):
    # A sharp BD placement is routed to A. Use +Z on both rails
    # with fair reversal of the pilot. Preserve BD as the blank tag.
    z = np.eye(3)[2]
    return answer(f, 1.0, z, z).sum()


def receiver(f, q, u, blank=True):
    mu = float(reciprocal(f))
    abc = np.r_[
        (1 - q) * (blank_probe(f) if blank else 1), answer(f, q, u, np.eye(3)[2])
    ]
    bins = abc @ tangent.ROUTER / 32
    p = np.r_[1 - abc.sum(), bins]
    close(p.sum(), 1)
    if blank:
        close(p[0], 1 - mu)
        capacity = bins @ tangent.BITS
        close(capacity / mu, 33 / 16 + q * (1.5 * u[2] - 9 / 16))
    return p


def differences(f):
    mu = float(reciprocal(f))
    p = receiver(f, Q, CENTER)
    close(p[1:] / mu, np.array(tangent.WORDS) / 64)
    out = {}
    for name, dq, du in zip(
        "qxyz", [STEP, 0, 0, 0], np.vstack([np.zeros(3), np.eye(3) * STEP]), strict=True
    ):
        args = [(Q + s * dq, CENTER + s * du) for s in (1, -1)]
        dp = (receiver(f, *args[0]) - receiver(f, *args[1])) / (2 * STEP)
        ds = -dp @ np.log(p) / mu
        dc = log(2) * (dp[1:] @ tangent.BITS) / mu
        dw, dcnd, dall = [
            (contrast(f, *args[0])[k] - contrast(f, *args[1])[k]) / (2 * STEP)
            for k in (
                "one_order_k_over_gain",
                "accepted_one_order_k",
                "all_levels_k_over_gain",
            )
        ]
        close(ds, -dc)
        close(ds, log(2) * dw)
        out[name] = {
            "entropy_nats_per_gain": ds,
            "action_k_per_gain": dw,
            "all_levels_k_per_gain": dall,
            "accepted_order_secant_k": dcnd,
        }
    # Keep every blank in the 19 bins. This changes the weight of
    # acceptance when the primary exposure changes.
    pbad = receiver(f, Q, CENTER, False)
    dpbad = (
        receiver(f, Q + STEP, CENTER, False) - receiver(f, Q - STEP, CENTER, False)
    ) / (2 * STEP)
    bad = -dpbad @ np.log(pbad) + log(2) * (dpbad[1:] @ tangent.BITS)
    assert abs(bad) > 0.1
    return {"tangents": out, "raw_unthinned_blank_dS_plus_dC_per_q": bad}


def tolerance(p, n):
    L = log(2 * 100000 * 1e6)
    return np.sqrt(2 * p * np.maximum(1 - p, 0) * L / n) + 2 * L / (3 * n)


def sample(rng, p):
    p = np.where(p < 1e-14, 0, p)
    close(p.sum(), 1)
    counts = rng.multinomial(N, p / p.sum())
    # Fixed family upper bound, inclusive of every retained zero.
    eps = tolerance(p, N)
    assert np.all(abs(counts / N - p) <= eps)
    return counts, eps


def bank(f, rng, calibration, n):
    mu = reciprocal(f)
    gamma, *w = f.normal
    names = ["BD", "DB input failed", "AC input failed"]
    names += [
        f"{path}{i}{x}"
        for path in ("AC", "DB")
        for i, x in enumerate(f.code)
        if x in "hj"
    ]
    names += ["++", "+-", "-+", "--"]
    trials = {}
    error = estimate = 0
    for name, v in [
        ("parallel", CENTER),
        ("opposite", -CENTER),
        ("pilot+", np.eye(3)[2]),
        ("pilot-", -np.eye(3)[2]),
    ]:
        missed, lines, _ = observe(f, Q, CENTER, v)
        p = np.r_[missed, lines]
        assert len(p) == len(names)
        counts, eps = sample(rng, p)
        trials[name] = {"probability": p.tolist(), "count": counts.tolist()}
        if name in ("parallel", "opposite"):
            estimate += (1 if name == "parallel" else -1) * counts[-3] / (N * float(mu))
            error += eps[-3] / float(mu)
    # A separate blank control with the actual BD marker reassigned.
    z = np.eye(3)[2]
    missed, lines, _ = observe(f, 1, z, np.zeros(3))
    p = np.r_[missed, lines]
    close(lines[1:3].sum(), float(mu))
    trials["blank_control"] = {
        "probability": p.tolist(),
        "count": sample(rng, p)[0].tolist(),
    }
    # Measured reciprocal calibration independent of this detector.
    assert calibration["word"] == f.code
    p_return = Q * float(mu)
    observed = calibration["AC_DB_return"][-2] / n
    eps = tolerance(p_return, n)
    assert abs(observed - p_return) < eps < observed
    ratio = estimate * p_return / observed
    score0 = -Q * R**2
    radius = (error * p_return + abs(score0) * eps) / observed
    assert abs(ratio - score0) < radius
    # Check axes by the actual 2k spectral meter on other matched copies.
    checks = 0
    for q, u in [
        (Q, CENTER),
        (3 / 8, CENTER),
        (Q, np.array([0.125, -0.25, 0.5])),
        (5 / 8, np.array([0, 0.125, 0.875])),
    ]:
        for axis in np.eye(3):
            answer(f, q, u, axis)
            checks += 1
        contrast(f, q, u)
        receiver(f, q, u)
    P = receiver(f, Q, CENTER)
    transcript, _ = sample(rng, P)
    score = contrast(f, Q, CENTER)
    assert abs(estimate - score["one_order_k_over_gain"]) < error
    close(score["parallel_pass_over_gain"], 4 * Q * float(gamma + w[2] * F(3, 4)) ** 2)
    return {
        "word": f.code,
        "normal": list(map(str, f.normal)),
        "det": str(f.gain),
        "gain": str(mu),
        "frames_visible_at_reference": bool(3 * gamma < 4),
        "categories": names,
        "trials": trials,
        "R_counts": transcript.tolist(),
        "R_probabilities": P.tolist(),
        "held_sign_pairs": checks,
        "scores": score,
        "sample_contrast_k_over_gain": estimate,
        "simultaneous_bound": error,
        "calibrated_by_Y_return": {
            "observed_pass": observed,
            "ratio": ratio,
            "simultaneous_bound_under_model": radius,
        },
        "response": differences(f),
        "angular": survey(f, Q, CENTER),
    }


def parity_witness(slow):
    # All six normals meet gamma*r<1 at r=3/4. Reverse YZ by
    # a full swap at BOTH boundaries, so the map stays positive.
    yz = slow[-1]
    rev = filters.Filter("00" + yz.code + "00", 4, (0, -1, -1), yz.denominator)
    assert rev.normal == (F(9, 7), F(0), F(-4, 7), F(-4, 7))
    points = slow[3:7] + [yz, rev]
    D = np.stack([paired.design(np.array(f.normal, float)) for f in points])
    # Mixed odd difference is 192/245 times the two axial differences.
    scale = float(F(192, 245))
    weights = np.array([-scale, scale, -scale, scale, 1, -1])
    close(weights @ D, 0)
    banks = []
    for i, f in enumerate(points):
        for z in (-1, -0.5, 0, 0.25, 0.75, 1):
            check = contrast(f, Q, np.array([0.0, 0.0, z]))
            control = (
                -4 * z * z
                if i < 4
                else (16 * (1 if i == 4 else -1) * z - 192 * z * z) / 49
            )
            close(check["all_levels_k_over_gain"], Q * control)
        banks.append(contrast(f, Q, CENTER))
    residuals = {k: weights @ np.array([r[k] for r in banks]) for k in banks[0]}
    close(residuals["one_order_k_over_gain"], 0)
    close(residuals["all_levels_k_over_gain"], 12 / 49)
    # Compute the independent matched-volume slope at the reference.
    from math import asin

    dz = 3 * sqrt(1 - R**2) * paired.balls.cap(asin(R)) / (4 * Q * R**2)
    return {
        "extra_word": rev.code,
        "extra_normal": list(map(str, rev.normal)),
        "extra_scores": banks[-1],
        "odd_difference_residuals": residuals,
        "full_residual_per_p_at_matched_volume": 32 * (Q * dz - R) / 49,
        "line_per_p_at_matched_volume": R**2 - 2 * Q * R * dz,
    }


def run():
    rng = np.random.default_rng(SEED)
    data = {
        "seed": SEED,
        "N": N,
        "registration": paired.entrance(),
        "ready": double.spare(),
        "delivery": delivery(),
        "preparation": preparation(),
        "q": Q,
        "u": CENTER.tolist(),
    }
    archive = (Path(compare.__file__).with_name("receipt.json")).read_bytes()
    data["calibration_sha256"] = sha256(archive).hexdigest()
    assert (
        data["calibration_sha256"]
        == "5c986bbefe130fa81041dcb2812175e63f5e0b117694ddafc6f45ff6b226a28c"
    )
    cal = json.loads(archive)
    assert (
        cal["q"] == Q and cal["source"]["manifest"] == data["registration"]["manifest"]
    )
    total = 0
    for name, gentle in [("slow", True), ("OPH", False)]:
        words = list(filters.survey(gentle))
        calibration = cal["banks"]["gentle" if gentle else "OPH"]
        records = [
            bank(f, rng, c, cal["N"]) for f, c in zip(words, calibration, strict=True)
        ]
        total += sum(len(r["categories"]) * 5 + 21 for r in records)
        design = np.array([paired.design(np.array(f.normal, float)) for f in words])
        target = np.array([1, 0, 0, 0, -1, 0, 0, -1, 0, -1])
        coeff = np.linalg.solve(
            design, [r["scores"]["one_order_k_over_gain"] for r in records]
        )
        close(coeff, -9 / 32 * target)
        if gentle:
            goal = min(map(reciprocal, words))
            for f, rec in zip(words, records, strict=True):
                keep = goal / reciprocal(f)
                assert (keep.denominator & (keep.denominator - 1)) == 0
                rec["equalize_fraction"] = str(keep)
                close(
                    float(keep) * np.array(rec["R_probabilities"])[1:],
                    float(goal) * np.array(tangent.WORDS) / 64,
                )
            data["slow_common_gain"] = str(goal)
            data["parity"] = parity_witness(words)
        data[name] = records
    assert total <= 100000
    data["frequency_checks"] = total
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    if parser.parse_args().write:
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(data, indent=1) + "\n"
        )
    print(data["frequency_checks"], data["slow_common_gain"])
