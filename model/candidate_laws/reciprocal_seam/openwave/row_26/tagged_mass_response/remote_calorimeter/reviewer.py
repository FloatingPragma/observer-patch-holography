"""Independent check from two archived inputs, no model or producer imports."""

from fractions import Fraction
from hashlib import sha256
from math import log, pi, sqrt
from itertools import combinations, permutations
import json
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
OW = HERE.parents[2]
MASS = HERE.parent / "released_source"
OPTICS = OW / "row_27/tagged_clock_survey"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def ingredients():
    source = json.loads((MASS / "source.json").read_text())
    field = json.loads((OPTICS / "source.json").read_text())
    assert source["manifest_sha256"] == field["manifest_sha256"] == MANIFEST
    rows = {int(k): v for k, v in source["rows"].items()}
    centers = [52, 40]
    edges = [(52, 40)] + [
        (u, v)
        for u in centers
        for slot, v in enumerate(rows[u]["neighbours"])
        if rows[u]["ports"][slot] >> 4 != 3 and v not in centers
    ]
    sites = [52, 40] + [v for u, v in edges[1:]]
    assert len(set(sites)) == 6 and len(edges) == 5
    stocks = list(
        permutations(range(6), 2)
    )  # indices of zero and minus-three; others +1
    initial = np.array([rows[s]["charge"] for s in sites], dtype=int)
    inc = np.zeros((6, 5), dtype=int)
    for i, (u, v) in enumerate(edges):
        inc[sites.index(u), i] = 1
        inc[sites.index(v), i] = -1
    old = np.array(
        [rows[u]["flux"][rows[u]["neighbours"].index(v)] for u, v in edges], dtype=int
    )
    flow = []
    for a, b in stocks:
        q = np.ones(6, dtype=int)
        q[a] = 0
        q[b] = -3
        correction = (
            np.linalg.lstsq(inc, q - initial, rcond=None)[0].round().astype(int)
        )
        assert np.array_equal(inc @ correction, q - initial)
        flow.append(old + correction)
    flow = np.array(flow, dtype=int)
    action = np.diag((flow**2).sum(axis=1) + 5 * 9)
    contact_blocks = []
    for k, (u, v) in enumerate(edges):
        a, b = sites.index(u), sites.index(v)
        perm = list(range(6))
        perm[a], perm[b] = b, a
        perm = [stocks.index((perm[c], perm[d])) for c, d in stocks]
        assert [perm[j] for j in perm] == list(range(30))
        action[range(30), perm] -= 9
        contact_blocks.append(((u, v), perm, flow[:, k] ** 2))
    levels, V = np.linalg.eigh(action / 18)
    assert min(np.diff(levels)) > 1e-7

    def group(x):
        return x if x < 2 else (2 if x < 4 else 4)

    groups = [(group(c), group(d)) for c, d in stocks]
    keys = sorted(set(groups))
    S = np.array(
        [[float(key == g) / groups.count(key) for key in keys] for g in groups]
    )
    D = (V**2) @ (V**2).T @ S
    E = action.diagonal() / 18 @ S
    assert S.shape == (30, 14) and np.allclose(D.sum(axis=0), 1)
    signal_edges = [(r[0], r[1]) for r in field["electric"]]
    C = np.zeros((len(signal_edges), 3), dtype=int)
    for j, face in enumerate(field["faces"]):
        for u, v in zip(face, face[1:] + face[:1]):
            C[signal_edges.index((min(u, v), max(u, v))), j] = 1 if u < v else -1
    # One complete electric update from zero magnetic reading:
    # E_1=(I-C C^T/9)E_0; later E evolves by its second-order recurrence.
    gram = C @ C.T
    E0 = np.repeat(np.array([e[2] for e in field["electric"]])[:, None], 30, axis=1)
    for j, (u, v) in enumerate(edges):
        E0[signal_edges.index((min(u, v), max(u, v)))] = (1 if u < v else -1) * flow[
            :, j
        ]
    prev = E0.astype(object)
    cur = (9 * np.eye(len(gram), dtype=int) - gram) @ prev
    target = signal_edges.index((200, 203))
    paths = [(-prev[target]).tolist(), (-cur[target]).tolist()]
    for n in range(2, 10):
        # integer values at mark 3+n, multiplied by 9**n
        prev, cur = cur, (18 * np.eye(len(gram), dtype=int) - gram) @ cur - 81 * prev
        paths.append((-cur[target]).tolist())
    return D, E, paths, V, action, stocks, contact_blocks


def stationary_witness(action):
    # A polynomial commutes with H. Impose zero sharp word probabilities on
    # its signed difference using integer arithmetic, then bound positivity.
    M = sp.Matrix(action.tolist())
    powers = [sp.eye(M.rows)]
    for _ in range(14):
        powers.append(powers[-1] * M)
    diag = sp.Matrix.hstack(*[x.diagonal().T for x in powers])
    (vector,) = diag.nullspace()
    q = sum(
        (coefficient * power for coefficient, power in zip(vector, powers)),
        sp.zeros(M.rows),
    )
    norm = max(sum(abs(x) for x in q.row(i)) for i in range(M.rows))
    step = q / (M.rows * norm)
    assert (
        M * q == q * M and q.diagonal() == sp.zeros(1, M.rows) and (q * M).trace() != 0
    )
    # I/30 +/- step have trace one and are positive by the row-sum bound.
    return abs(float((2 * step * M / 18).trace()))


def active_minimality(paths, vectors, action, contact_blocks, parity_gap):
    # For one exchanged pair the dephasing channel averages conjugation by
    # I and by the unit, traceless part of that pair's two-level generator.
    # A stock-bin observable has no matrix elements between different pairs.
    stationary_probs = {"idle": vectors**2}
    for (u, v), permutation, energy in contact_blocks:
        involution = np.eye(len(permutation))
        for i, j in enumerate(permutation):
            if i >= j:
                continue
            delta = (energy[i] - energy[j]) / 2
            inv = np.array([[delta, -9], [-9, -delta]]) / np.hypot(delta, 9)
            involution[np.ix_([i, j], [i, j])] = inv
        assert np.max(abs(involution @ involution - np.eye(30))) < 1e-12
        stationary_probs[f"{u}-{v}"] = (vectors**2 + (involution @ vectors)**2) / 2
    levels = np.diag(vectors.T @ action @ vectors) / 18
    out = {}
    banks = json.loads((HERE / "active.json").read_bytes())
    assert banks["original_contacts"] == [list(edge) for edge, _, _ in contact_blocks]
    for mark in (5, 6):
        sample = paths[mark - 3]
        bins = np.array([[x == k for x in sample] for k in sorted(set(sample))])
        settings = {k: bins @ v for k, v in stationary_probs.items()}
        smallest = None
        acceptable = []
        missing_norm = []
        for amount in range(1, 7):
            for subset in combinations(settings, amount):
                matrix = np.vstack([settings[key] for key in subset])
                # Directly fit one set of bin scores per chosen setting
                # against all thirty stationary energy eigenpreparations.
                weights = np.linalg.lstsq(matrix.T, levels, rcond=1e-10)[0]
                error = float(np.linalg.norm(weights @ matrix - levels))
                if error < 1e-8:
                    if smallest is None:
                        smallest = amount
                    if amount == smallest:
                        acceptable.append(list(subset))
                elif smallest is None or amount < smallest:
                    missing_norm.append((amount, error))
        assert smallest == 3 and acceptable
        lower = min(error for amount, error in missing_norm if amount < smallest)
        assert lower > 1e-5
        # Read the recorded count tables. Derive every bin score independently
        # from the two raw snapshots before examining either measured contrast.
        bank = banks["marks"][str(mark)]["parity_control"]
        selected = [list(settings)[k] for k in bank["settings"]]
        assert selected in acceptable
        effects = np.vstack([settings[key] for key in selected])
        scores = np.linalg.lstsq(effects.T, levels, rcond=1e-10)[0]
        assert max(abs(scores @ effects - levels)) < 1e-8
        scores = scores.reshape(smallest, -1)
        counts = np.array(bank["bins"], dtype=np.int64)
        n = bank["copies_per_arm_per_setting"]
        assert np.min(counts) >= 0 and np.all(counts.sum(axis=-1) == n)
        observed = float(np.sum((counts[0] - counts[1]) * scores) / n)
        widths = np.ptp(scores, axis=1)
        error = sqrt(log(400) * sum(widths**2) / n)
        error += 2 * sum(widths) * (sqrt(30) * 1e-8 + pi * 2**-40 / 2 + 16 / 2**32)
        assert abs(parity_gap - observed) < error < abs(observed)
        assert abs(observed - bank["estimated_contrast"]) < 1e-8
        out[mark] = {
            "minimum_settings": smallest,
            "minimizers": acceptable,
            "least_shorter_subset_residual": lower,
            "counts_estimate": observed,
            "simultaneous_99_halfwidth": float(error),
        }
    return out


def audit():
    D, E, paths, V, action, stocks, contact_blocks = ingredients()

    def partition(sample):
        bins = sorted(set(sample))
        return bins, np.array(
            [[int(key == x) for x in sample] for key in bins], dtype=float
        )

    outputs = {k + 3: len(set(sample)) for k, sample in enumerate(paths)}
    assert outputs[3] == outputs[4] == 1 and outputs[5] == 14 and outputs[6] == 30
    bins, P = partition(paths[2])
    M = P @ D
    w = np.linalg.solve(M.T, E)
    sigma = np.linalg.svd(M, compute_uv=False)
    assert sigma[-1] > 0.0127 and max(abs(w @ M - E)) < 1e-12
    # The normalized dressed-even and dressed-odd sources start on the
    # placements (52,40) and (40,52). Remove their entire stationary
    # sharp-probability difference with positive mixtures of the selectors.
    first, other = stocks.index((0, 1)), stocks.index((1, 0))
    parity = (V**2) @ (2 * V[first] * V[other])
    adjustment = np.linalg.lstsq(D, parity, rcond=1e-12)[0]
    assert np.max(abs(parity - D @ adjustment)) < 1e-12 and abs(sum(adjustment)) < 1e-12
    normalization = 1 + sum(np.maximum(adjustment, 0))
    gap = (2 * action[first, other] / 18 - E @ adjustment) / normalization
    assert abs(gap) > 0.08
    data = json.loads((OPTICS / "matched-pilot.json").read_text())
    comparisons = {}
    for name, reading in data["protocols"].items():
        bank = reading["first_differential_mark_bank"]
        assert [Fraction(x, 81) for x in bins] == list(map(Fraction, bank["outcomes"]))
        n = bank["copies_per_arm"]
        counts = np.array(bank["counts"])
        assert min(counts.ravel()) >= 0 and np.array_equal(counts.sum(axis=1), [n, n])
        observed = float((counts[0] - counts[1]) @ w / n)
        tolerance = (max(w) - min(w)) * (
            sqrt(log(400) / n) + 2 * sqrt(30) * 1e-8 + 8 / 2**32
        )
        target = reading["interior_contrast_before_sharp"]
        assert abs(observed - target) < tolerance
        comparisons[name] = {
            "counts_estimate": observed,
            "target": target,
            "simultaneous_99_halfwidth": float(tolerance),
        }
    return dict(
        bin_counts=outputs,
        singular_value_min=float(sigma[-1]),
        singular_value_max=float(sigma[0]),
        weight_span=list(map(float, (w.min(), w.max()))),
        comparisons=comparisons,
        active_minimality=active_minimality(paths, V, action, contact_blocks, gap),
        accessible_even_minus_odd_gap=float(gap),
        unrestricted_stationary_exact_gap=stationary_witness(action),
        input_sha256={
            str(p.relative_to(OW)): sha256(p.read_bytes()).hexdigest()
            for p in (
                MASS / "source.json",
                OPTICS / "source.json",
                OPTICS / "matched-pilot.json",
                HERE / "active.json",
            )
        },
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The reviewer checks require assertions.")
    print(json.dumps(audit(), indent=2))
