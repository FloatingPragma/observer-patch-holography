"""Compare two blinded preparations with the same fixed pilot operations.

The detector uses independent terminal records. A pair of local random
bits removes the nonzero reading of two samples of the same preparation.
There is no supplied sign, position, target distribution or height.
"""

import json
from math import exp

import numpy as np

from . import aligned, pulse_source, reply_chart
from . import reply_pulse as rp
from . import station_response as stations
from .registration import HERE, digest

SEED = 202612153
MAX = 21
CAP = 1024
GATES = 8192
HALF = 65536


def gate_probability(p, cap=CAP):
    # Total weight of a first success after n-1 continuations.
    alive = np.ones_like(p, dtype=float)
    hit = np.zeros_like(alive)
    for n in range(1, cap + 1):
        hit += alive * p
        alive *= (1 - p) * (1 - 0.5 / n)
    return hit, alive


def gate_stream(samples, loss, gen):
    # Mendo (arXiv:1612.08923), Algorithm 1, exponent 1/2.
    # Advance sequentially through fresh PAIRS, never retry one pair.
    p = loss[samples[::2], samples[1::2]] / MAX
    assert p.min() >= 0 and p.max() <= 1
    bits = gen.random(len(p)) < p
    toss = gen.random(len(p))
    out = []
    step = 0
    for used, hit in enumerate(bits, 1):
        step += 1
        if hit or step == CAP or toss[used - 1] < 0.5 / step:
            out.append(int(hit))
            step = 0
            if len(out) == GATES:
                return np.array(out), used
    raise ValueError("insufficient fresh terminal pairs")


def measure(counts, loss, gen):
    # Independent random order conditional on the recorded counts.
    # Under iid sampling this restores the law of the original sequence.
    a, b, bits, used = [], [], [], []
    for row in counts:
        fresh = gen.permutation(np.repeat(np.arange(len(row)), row))
        assert len(fresh) == 4 * HALF
        a.append(fresh[:HALF])
        b.append(fresh[HALF : 2 * HALF])
        hit, cost = gate_stream(fresh[2 * HALF :], loss, gen)
        bits.append(hit)
        used.append(cost)
    direct = np.array([[loss[x, y].mean() for y in b] for x in a])
    co = np.array(bits).reshape(len(bits), 2, -1).mean(axis=2)
    correction = MAX * np.outer(co.mean(axis=1), co.mean(axis=1))
    np.fill_diagonal(correction, MAX * co.prod(axis=1))
    return (direct + direct.T) / 2, correction, used, (co * (GATES // 2)).astype(int)


def distance_gram(d):
    # Stops 1,2,5,6 in that order. Use the unmodified self-comparisons.
    idx = [0, 1, 4, 5]
    f = d[np.ix_(idx, idx)]
    return (f[0:1, 1:] + f[1:, 0:1] - f[1:, 1:] - f[0, 0]) / 2


def predict_pair(d):
    # Locate stops three and four from ranges to the four references.
    # Their mutual distance is withheld. All values in squared resolution units.
    ref = [0, 1, 4, 5]
    g = distance_gram(d)
    against = d[np.ix_([2, 3], ref)]
    dots = (against[:, :1] + np.diag(g) - against[:, 1:]) / 2
    delta = dots[0] - dots[1]
    return float(delta @ np.linalg.solve(g, delta))


def extra_channel(weights, f):
    # A second allowed comparison once two local calibrations are admitted.
    # The sharp additional test is a fresh E answer vs any other answer.
    q = weights[:, rp.NAMES.index(1597173645)]
    split = np.sqrt(f.diagonal()[:, None] * np.column_stack((q, 1 - q)))
    d = f - split @ split.T
    g = (d[0, 1:] + d[1:, 0:1] - d[1:, 1:]) / 2
    assert np.linalg.eigvalsh(g)[1] > 0.0
    return d, np.linalg.eigvalsh(g)


def process(samples, table, bank):
    loss = 1 / table - 1
    assert loss.min() > -1e-10 and loss.max() < MAX + 1e-10
    loss = np.clip(loss, 0, MAX)
    counts = np.zeros((len(samples), len(table)), dtype=int)
    for row, found in zip(counts, samples, strict=True):
        for x, freq, _ in found:
            row[x] = round(pulse_source.SAMPLES * freq)
    direct, co, used, hits = measure(counts, loss, np.random.default_rng(SEED + bank))

    # Open the dyadic frequencies only after recording all scores.
    measured = direct - co
    reflected = direct + co
    weights = np.zeros_like(counts, dtype=float)
    for row, found in zip(weights, samples, strict=True):
        for x, _, prob in found:
            row[x] = prob
    f = weights @ loss @ weights.T
    p = f.diagonal() / MAX
    assert min(p) >= 1 / 42 - 1e-11 and max(p) < 0.42**2
    rate, tail = gate_probability(p)
    ideal = f - MAX * np.sqrt(np.outer(p, p))
    finite = f - MAX * np.outer(rate, rate)
    assert np.max(abs(ideal - finite)) < 1e-9
    raw = counts / pulse_source.SAMPLES
    raw_cross = raw @ loss @ raw.T
    raw_gate = gate_probability(raw_cross.diagonal() / MAX)[0]
    empirical = raw_cross - MAX * np.outer(raw_gate, raw_gate)
    raw_gram, gram = (distance_gram(t) for t in (empirical, finite))
    low = np.tril_indices(len(p), k=-1)
    error = np.max(abs(measured - ideal)[low])
    alternative = np.min((2 * f - ideal - measured)[low])
    assert error < 0.74 and alternative > 1.26
    assert np.linalg.eigvalsh(gram).min() > 0
    assert abs(np.linalg.det(gram) - (91 / 768) ** 2 * (3 / 4) ** 3) < 1e-9
    held = predict_pair(finite)
    assert abs(held - ideal[2, 3]) < 1e-9
    split, spectrum = extra_channel(weights, f)
    return {
        "receiver": rp.CENTRES[bank],
        "seed": SEED + bank,
        "hits_in_halves": hits.tolist(),
        "paired_trials_used": used,
        "direct": direct.round(10).tolist(),
        "corrected": measured.round(10).tolist(),
        "reversed": reflected.round(10).tolist(),
        "max_error_distinct": round(float(error), 10),
        "min_difference_from_reflected": round(float(alternative), 10),
        "max_cap_probability": float(max(tail)),
        "max_cap_error": float(np.max(abs(ideal - finite))),
        "limiting_squared_ranges": ideal.round(10).tolist(),
        "raw_frequency_gram_determinant": round(float(np.linalg.det(raw_gram)), 10),
        "recovered_gram_determinant": round(float(np.linalg.det(gram)), 10),
        "minimum_eigenvalue": round(float(np.linalg.eigvalsh(gram)[0]), 10),
        "stop_three_four_prediction": round(held, 12),
        "stop_three_four_reading": round(float(ideal[2, 3]), 12),
        "two_channel_stop_one_two": round(float(split[0, 1]), 10),
        "two_channel_gram_eigenvalues": spectrum.round(10).tolist(),
    }


def run():
    chart = reply_chart.board()
    src, d = aligned.read()
    board = aligned.patch(d)
    data = json.loads(pulse_source.FILE.read_bytes())
    assert (
        src["manifest_sha256"]
        == chart.meta["manifest_sha256"]
        == data["manifest_sha256"]
    )
    calibration = np.rint(rp.GRID * rp.lookup(chart, rp.pool(chart), rp.RELAYS))
    results = []
    for bank in range(2):
        samples = stations.receiver_input(bank, data, calibration[:, bank], board[0])
        comparison = process(samples[1:], stations.plane(src, board, bank), bank)
        results.append(comparison)
    return {
        "manifest_sha256": src["manifest_sha256"],
        "replies_sha256": digest(pulse_source.FILE),
        "stations_sha256": digest(HERE / "station_response.json"),
        "stops": [1, 2, 3, 4, 5, 6],
        "cap": CAP,
        "gates": GATES,
        "pair_trials_per_distinct_comparison": 2 * HALF,
        "risk_for_completed_tests": 24 * exp(-2 * GATES * 0.03**2)
        + 60 * exp(-4 * HALF * (0.18 / MAX) ** 2),
        "teams": results,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
