"""Neutral exchange interferometry and modular-response tests on one tagged charged birth."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, log, sqrt
from pathlib import Path

import numpy as np

from .. import measure as source


HERE = Path(__file__).resolve().parent
EXPOSURE = Q(1, 512)
SHOTS = 2**36
SEED = 2026120903
CENTER_ENERGY = 70 + Q(23, 18)


def regional_tellers(graph, words):
    """Evaluate each joint bond parity separately on all four words."""
    occupied = [dict(zip(word[0], range(1, 6), strict=True)) for word in words]
    field = {(u, v): f for u, v, f in words[0][1]}
    assert all(word[1] == words[0][1] for word in words)
    bonds = sorted(
        set(field)
        | {
            tuple(sorted((u, v)))
            for stocks in occupied
            for u in stocks
            for v in graph[u]
        }
    )
    ledger = []
    for u, v in bonds:
        load, exchange, cross = [], [], []
        for i, stocks in enumerate(occupied):
            left, right = stocks.get(u, 0), stocks.get(v, 0)
            load.append(8 * (bool(left) != bool(right)))
            exchange.append(Q(int(left != right), 2))
            if left == right:
                continue
            # A native full exchange has unit amplitude. An odd-parity teller
            # therefore has off-diagonal -1/2 when all other records still match.
            swap = source.swap_term(left, right, field.get((u, v), 0))
            for j in range(i):
                other = occupied[j]
                if (swap.left, swap.right, swap.flux) != (
                    other.get(u, 0),
                    other.get(v, 0),
                    field.get((u, v), 0),
                ):
                    continue
                if all(
                    other.get(w, 0) == stock
                    for w, stock in stocks.items()
                    if w not in (u, v)
                ):
                    cross.append([j, i])
        ledger.append(
            dict(
                owners=[u, v],
                load=load,
                odd=list(map(str, exchange)),
                electric=str(Q(field.get((u, v), 0) ** 2, 18)),
                interferes=cross,
            )
        )
    return ledger


def centered_columns(acts, word):
    columns = [{word: Q(1)}]
    for _ in range(4):
        prior = columns[-1]
        nxt = source.propagate(acts, prior, 1)
        for w, value in prior.items():
            nxt[w] = nxt.get(w, 0) - CENTER_ENERGY * value
        columns.append({w: value for w, value in nxt.items() if value})
    return columns


def receiver(arms, owner, rng, count_radius):
    """Release both phases. Read the neutral stock at the named destination."""
    filtered = [
        [{w: a for w, a in col.items() if w[0][3] == owner} for col in columns[:4]]
        for columns in arms
    ]
    t = float(EXPOSURE)
    factors = [(-1j * t) ** k / factorial(k) for k in range(4)]
    detected = []
    for cols in filtered:
        keys = set().union(*cols)
        detected.append(
            {
                w: sum(
                    z * float(col.get(w, 0))
                    for z, col in zip(factors, cols, strict=True)
                )
                for w in keys
            }
        )
    keys = set(detected[0]) | set(detected[1])
    probabilities = [
        sum(
            abs(detected[0].get(w, 0) + phase * detected[1].get(w, 0)) ** 2
            for w in keys
        )
        / 2
        for phase in (1j, -1j)
    ]
    # The Taylor remainder for a unitary on each opening column is bounded
    # by the next power on that column, even when the global field is unbounded.
    norms = [sqrt(float(sum(x * x for x in arm[4].values()))) for arm in arms]
    amp_err = t**4 * sum(norms) / (sqrt(2) * factorial(4))
    prob_err = (2 + amp_err) * amp_err + 1e-12
    # Bound the finite-exposure bias independently of the unknown linear term.
    # The even powers give zero in the signed imaginary-phase comparison.
    tail = Q(0)
    for k, col in enumerate(filtered[0]):
        for order, other in enumerate(filtered[1]):
            degree = k + order
            if degree < 3 or degree % 2 == 0:
                continue
            overlap = sum(a * other.get(w, 0) for w, a in col.items())
            tail += (
                2 * abs(overlap) * EXPOSURE**degree / (factorial(k) * factorial(order))
            )
    bias = float(tail) / t + 2 * prob_err / t
    counts = [int(rng.binomial(SHOTS, p)) for p in probabilities]
    estimate = -(counts[0] - counts[1]) / (SHOTS * t)
    # The count simulator uses the cubic approximation. First transfer counts
    # to actual finite-time probabilities, then bound their distance to the slope.
    halfwidth = 2 * (count_radius + prob_err) / t + bias
    return dict(
        receiver=owner,
        counts_plus_i_minus_i=counts,
        forecast_plus_i_minus_i=[round(p, 12) for p in probabilities],
        probability_approximation_bound=round(prob_err + 1e-12, 12),
        release_slope_bias_bound=round(bias + 1e-9, 9),
        energy_contrast_simultaneous_99=[
            np.floor((estimate - halfwidth) * 1e5) / 1e5,
            np.ceil((estimate + halfwidth) * 1e5) / 1e5,
        ],
    )


def supported_reference(owners, rng):
    """Reconstruct an independently prescribed source reference from simulated joint readings."""
    eye = np.eye(4)

    def parity(a, b, phase):
        return (eye[a] + phase * eye[b]) / sqrt(2)

    sigma = eye / 8
    for b in range(1, 4):
        v = parity(0, b, 1)
        sigma += np.outer(v, v) / 6
    assert np.allclose(np.linalg.eigvalsh(sigma), np.array([3, 5, 5, 11]) / 24)
    n = 2**28
    # Four sharp probabilities and two outcomes in each of twelve parity bases.
    eps = sqrt(log(2 * (4 + 24) / 0.01) / (2 * n))
    sharp = rng.multinomial(n, sigma.diagonal()).tolist()
    estimate = np.diag(np.asarray(sharp, dtype=complex) / n)
    counts = []
    pairs = list(combinations(range(4), 2))
    for a, b in pairs:
        panel = {}
        measured = []
        for label, phase in (("real", 1), ("quadrature", 1j)):
            v, w = (parity(a, b, p) for p in (phase, -phase))
            pp, pm = (np.vdot(z, sigma @ z).real for z in (v, w))
            bank = rng.multinomial(n, [pp, pm, 1 - pp - pm]).tolist()
            panel[label] = bank
            measured.append((bank[0] - bank[1]) / (2 * n))
        estimate[a, b] = measured[0] - 1j * measured[1]
        estimate[b, a] = estimate[a, b].conjugate()
        counts.append(dict(neutral_owners=[owners[a], owners[b]], counts=panel))
    vals, vecs = np.linalg.eigh(estimate)
    delta = (1 + 3 * sqrt(2)) * eps
    min_eig = vals[0] - delta
    assert min_eig > 0
    # Resolvent formula for log: operator error <= delta / common lower eigenvalue.
    slope_error = 2 * delta / min_eig
    modular = (vecs * -np.log(vals)) @ vecs.conj().T

    def entropy(matrix):
        eigen = np.linalg.eigvalsh(matrix)
        assert eigen[0] > 0
        return -np.dot(eigen, np.log(eigen))

    mix = 1 / 4096
    finite_error = 2 * mix / ((1 - mix) / 8)
    for (a, b), rec in zip(pairs, counts, strict=True):
        plus, minus = (parity(a, b, z) for z in (1, -1))
        changed = [(1 - mix) * sigma + mix * np.outer(v, v) for v in (plus, minus)]
        finite = (entropy(changed[0]) - entropy(changed[1])) / mix
        exact = -log(11 / 3) / 2 if a == 0 else log(625 / 297) / 6
        measured_slope = 2 * modular[a, b].real
        assert abs(exact - finite) <= finite_error
        assert abs(exact - measured_slope) <= slope_error
        rec.update(
            exact_entropy_slope=round(exact, 12),
            finite_entropy_secant=round(finite, 12),
            entropy_slope_simultaneous_99=[
                np.floor((measured_slope - slope_error) * 1e5) / 1e5,
                np.ceil((measured_slope + slope_error) * 1e5) / 1e5,
            ],
        )
    return dict(
        reference="half uniform four-position mixture, half uniformly chosen even parity on one star bond",
        sharp_counts=sharp,
        shots_per_reference_basis=n,
        comparisons=counts,
        min_eigenvalue_lower_99=round(min_eig, 6),
        mixing_fraction="1/4096",
        finite_entropy_secant_error_bound=finite_error,
    )


def run():
    manifest = (
        source.ARCHIVE / source.RELEASE / "observations" / source.RUN / "manifest.json"
    )
    assert sha256(manifest.read_bytes()).hexdigest() == source.MANIFEST
    rows, graph = source.stage.graph_for(source.stage.CAMERAS, "face")
    variants = source.prepare(rows, graph)
    names = [
        "park",
        str(source.BIRTH),
        *sorted(set(variants) - {"park", str(source.BIRTH)}),
    ]
    words = [variants[name] for name in names]
    owners = [w[0][3] for w in words]
    touched = {u for w in words for u in w[0]}
    for _ in range(4):
        assert all(None not in rows[v][4] for v in touched)
        touched |= {u for v in touched for u in graph[v]}
    ledger = regional_tellers(graph, words)
    energy = [[Q(0) for _ in words] for _ in words]
    for rec in ledger:
        for k in range(len(words)):
            energy[k][k] += rec["load"][k] + Q(rec["odd"][k]) + Q(rec["electric"])
        for a, b in rec["interferes"]:
            energy[a][b] = energy[b][a] = energy[a][b] - Q(1, 2)
    acts = source.generator(graph)
    columns = [centered_columns(acts, w) for w in words]
    for i, w in enumerate(words):
        for j, cols in enumerate(columns):
            assert cols[1].get(w, 0) + (CENTER_ENERGY if i == j else 0) == energy[i][j]

    rng = np.random.default_rng(SEED)
    tests = list(combinations(range(len(words)), 2))
    count_radius = sqrt(log(2 * 2 * len(tests) / 0.01) / (2 * SHOTS))
    comparisons = []
    for a, b in tests:
        rec = receiver([columns[a], columns[b]], owners[b], rng, count_radius)
        contrast = 2 * energy[a][b]
        assert contrast == (-1 if a == 0 else 0)
        lo, hi = rec["energy_contrast_simultaneous_99"]
        assert lo <= contrast <= hi and hi - lo < 0.1
        comparisons.append(
            dict(
                neutral_owners=[owners[a], owners[b]],
                even_minus_odd_work=str(contrast),
                sharp_total_variation="0",
                native_full_release=rec,
            )
        )
    diag = [energy[i][i] for i in range(len(words))]
    assert [v - diag[0] for v in diag] == [0, -33, 0, 0]
    return dict(
        release=source.RELEASE,
        run=source.RUN,
        manifest_sha256=source.MANIFEST,
        camera_sha256=sha256(
            (source.stage.CAMERAS / "face.json").read_bytes()
        ).hexdigest(),
        charged_owner=source.ROOT,
        source_pair=[source.BIRTH, source.PARTNER],
        sharp_source_words=[
            dict(
                neutral_owner=w[0][3], owners_colour1_colour2_colour3_neutral_lower=w[0]
            )
            for w in words
        ],
        energy_order_neutral_owners=owners,
        budget_units="native contact action generator, electric at unit gain",
        complete_energy_matrix=[list(map(str, row)) for row in energy],
        compared_bonds=ledger,
        exposure=str(EXPOSURE),
        copies_per_phase=SHOTS,
        seed=SEED,
        simultaneous_99_count_radius=count_radius,
        coherent_controls=comparisons,
        uniform_blank_probabilities=["1/4"] * 4,
        any_full_support_sharp_reference_parity_entropy_slopes=["0"] * len(tests),
        best_diagonal_modular_reader_operator_error_per_abs_beta="sqrt(3)/2",
        phase_sensitive_reference=supported_reference(owners, rng),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    target = HERE / "readings.json"
    if args.verify:
        assert data == target.read_text()
    else:
        target.write_text(data)
    print(
        "Verified the six same-birth phase controls, source budget and neutral-port releases."
    )
