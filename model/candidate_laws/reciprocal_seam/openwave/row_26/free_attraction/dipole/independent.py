"""Measure one held site in 5,040 unreduced words with simulated count banks.

The four momenta and source profiles are not tuned to any bank. The launch
coefficients come from the source-split line of the singlet calculation.
The pulse, parity calibration and positions are recomputed on labeled words.
"""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from math import asin, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply

from .....electric import CHARGE_THIRDS, swap_term
from ....experiments.star_source import chart
from ....receipts import matches
from .measure import analyze, settings
from .release import EDGES, swaps

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[3] / "runs"
N = 2**48
SEED = 2026121201
TAU = 1 / 4
# At most 4 settings x (9 parity banks x 16 entries + 2 stock banks
# x 3 readings) plus a hand. One envelope covers all of them.
READINGS = 601
BOUND = sqrt(log(2 * READINGS / 0.01) / (2 * N))


def build():
    # Each assignment places the three distinct colours and the weak lower.
    # No antisymmetry reduction or calibrated inertia enters the evolution.
    labels = []
    for addresses in permutations(range(10), 4):
        word = [4] * 10
        for i, a in enumerate(addresses):
            word[a] = (1, 2, 3, 5)[i]
        labels.append(tuple(word))
    index = {label: i for i, label in enumerate(labels)}
    n = len(index)
    tags = np.array(labels)
    charge = np.asarray(CHARGE_THIRDS)[tags]
    fields = np.zeros((n, len(EDGES)), int)
    for j in range(len(EDGES) - 1, -1, -1):
        a, b = EDGES[j]
        fields[:, j] = (
            sum(fields[:, k] for k, (x, y) in enumerate(EDGES) if x == b) - charge[:, b]
        )
    assert np.array_equal(fields[:, :3].sum(axis=1), charge[:, 0])
    h = 9 * eye(n, format="csr")
    maps = []
    for j, (a, b) in enumerate(EDGES):
        ordered = []
        for i, x in enumerate(labels):
            term = swap_term(x[a], x[b], int(fields[i, j]))
            out = list(x)
            out[a], out[b] = term.left, term.right
            dest = index[tuple(out)]
            ordered.append(dest)
            assert fields[dest, j] == term.flux
        perm = np.array(ordered)
        assert np.array_equal(perm[perm], np.arange(n))
        h -= coo_matrix((np.ones(n), (perm, np.arange(n))), shape=(n, n))
        maps.append(perm)
    # Only the initialization reads the supplied colour line.
    packed = {tuple(w): i for i, w in enumerate(swaps(4)[0])}
    amplitudes = np.zeros(n)
    source = np.zeros(n, int)
    for i, word in enumerate(labels):
        colours = [v for v in word if v in (1, 2, 3)]
        parity = sum(a > b for j, a in enumerate(colours) for b in colours[j + 1 :])
        amplitudes[i] = (-1) ** parity / sqrt(6)
        source[i] = packed[tuple(1 if v in (1, 2, 3) else v for v in word)]
    return tags, fields, h / 2, maps, source, amplitudes


def draw(rng, p):
    assert min(p) >= -1e-13 and abs(sum(p) - 1) < 1e-11
    p = np.maximum(p, 0)
    # Place the largest bin last to avoid the floating residual of
    # the sequential binomial construction landing on a tiny outcome.
    idx = np.argsort(p, kind="stable")
    counts = np.empty(len(p), dtype=np.int64)
    counts[idx] = rng.multinomial(N, p[idx] / p.sum())
    assert int(counts.sum()) == N
    return counts / N


def calibration(rng, maps, psi, y):
    chi = np.zeros((4, 4))
    exact = np.zeros_like(chi)
    for perm in maps:
        # Unordered stock positions are read alongside exchange parity.
        # A fixed word is its own even outcome.
        p = np.arange(len(psi))
        left = p[p <= perm]
        right = perm[left]
        pair = left != right
        even = np.where(pair, (psi[left] + psi[right]) / sqrt(2), psi[left])
        odd = (psi[left] - psi[right]) / sqrt(2)
        prob = np.r_[even**2, odd**2]
        delta = y[left] - y[right]
        for out, bank in ((chi, draw(rng, prob)), (exact, prob)):
            plus, minus = np.split(bank, 2)
            out += 0.5 * delta.T @ ((plus - minus)[:, None] * delta)
    # A product of two coordinate differences has the same value
    # for both members of the unordered word pair.
    hat = chi[:2, 2:] @ np.linalg.inv(chi[2:, 2:])
    true = exact[:2, 2:] @ np.linalg.inv(exact[2:, 2:])
    # Operator norm of a two by two error <= twice the maximum entry.
    # For a single swap |delta X| <= 1/(4 sqrt 3), |delta D| <= 4/sqrt 3.
    eps_xd, eps_dd = 18 * BOUND / 3, 18 * BOUND * 16 / 3
    rho = np.linalg.eigvalsh(chi[2:, 2:]).min() - eps_dd
    assert rho > 0
    error = (eps_xd + np.linalg.norm(hat, 2) * eps_dd) / rho
    assert np.linalg.norm(hat - true, 2) < error
    return hat, true, error


def measure(rng, data, row, name):
    tags, f, kinetic, maps, index, signs = data
    pos = np.column_stack((row["inward"], row["transverse"]))
    y = np.column_stack(((tags != 4) @ pos / 4, np.asarray(CHARGE_THIRDS)[tags] @ pos))
    _, M, g, choices = settings(row)
    line, weights = choices[name]
    reference = analyze(M, g, line, weights)
    v = np.linalg.eigh(weights)[1][:, -1]
    psi = signs * (line.mode @ v)[index]
    h0 = kinetic + diags((f**2).sum(axis=1) / 18)
    assert np.linalg.norm(h0 @ psi - line.energy * psi) < 1e-10
    hat, true, eps = calibration(rng, maps, psi, y)
    assert np.max(abs(true - reference["polarimeter"])) < 1e-10
    # Reconstruct both histories, retaining the actual local squared
    # fields, including the branch-independent incident energy.
    h = kinetic + diags(((f + np.asarray(row["flux"])) ** 2).sum(axis=1) / 18)
    blank, actual = (abs(expm_multiply(-1j * TAU * a, psi)) ** 2 for a in (h0, h))
    calibrated = y[:, 0] - y[:, 2:] @ hat[0]
    exact = (actual - blank) @ (y[:, 0] - y[:, 2:] @ true[0])
    difference = draw(rng, actual) - draw(rng, blank)
    estimated = difference @ calibrated
    # Condition on independent calibration counts in the position test.
    # Then transport the dipole error to the ideal inertial coordinate.
    max_dipole = np.linalg.norm(difference @ y[:, 2:]) + 2 * BOUND * np.linalg.norm(
        np.ptp(y[:, 2:], axis=0)
    )
    half = 2 * BOUND * np.ptp(calibrated) + eps * max_dipole
    assert abs(estimated - exact) < half and abs(estimated) > half
    assert (exact > 0) == (name == "lower")
    return dict(
        exact=round(float(exact), 11),
        estimated=round(float(estimated), 11),
        lower_bound=float(np.floor((estimated - half) * 1e11) / 1e11),
        upper_bound=float(np.ceil((estimated + half) * 1e11) / 1e11),
        calibration_error_bound=float(np.ceil(eps * 1e10) / 1e10),
    )


def result():
    rng = np.random.default_rng(SEED)
    graph, reverse, enrolled = chart.archive(4)
    geo = chart.sphere(graph, reverse, enrolled)
    row = geo["probes"][0]
    excluded = set(
        row["addresses"]
        + geo["positive_tips"]
        + geo["reverse_positive_tips"]
        + [geo["negative"], geo["reverse_negative"]]
    )
    hand = next(
        [int(a), int(graph[a, s])]
        for a, s in zip(*np.where(enrolled))
        if a not in excluded and graph[a, s] not in excluded
    )
    transfer = rng.binomial(N, sin(TAU / 2) ** 2) / N
    lo, hi = [2 * asin(sqrt(transfer + shift)) for shift in (-BOUND, BOUND)]
    assert 0 < lo < TAU < hi < 1
    data = build()
    readings = {}
    for sign in (1, -1):
        current = dict(row, flux=[sign * x for x in row["flux"]])
        readings["negative_near" if sign == 1 else "positive_near"] = {
            mode: measure(rng, data, current, mode) for mode in ("lower", "upper")
        }
    return dict(
        manifest_sha256=sha256((RUNS / "manifest.json").read_bytes()).hexdigest(),
        release="20261203-electric-seams-v1",
        addresses=row["addresses"],
        seed=SEED,
        virtual_trials=N,
        hand=hand,
        clock=[round(lo, 10), round(hi, 10)],
        shifts=readings,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    data = result()
    if args.verify:
        if not matches(HERE / "counts.json", data):
            raise ValueError("Changed labeled-word pulse")
        print("Verified the 5,040-word trial and all simulated position banks.")
    else:
        print(json.dumps(data, indent=2))
