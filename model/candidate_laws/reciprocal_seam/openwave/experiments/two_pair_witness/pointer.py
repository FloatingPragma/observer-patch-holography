"""Reconstruct probabilities from stepped kicks, vacuum covariance and reader effects."""
import itertools
import os
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np

from verify import coefficients, expected_score, require, settings

SIGNS = list(itertools.product((1, -1), repeat=2))
WORDS = list(itertools.product((0, 1), repeat=2))


def field_overlap(cohort, i, j, count):
    from study import collider

    if not hasattr(cohort, "pointer_field"):
        cohort.pointer_field = collider(cohort.root, "model").Field(cohort.chart)
        cohort.pointer_vacuum = cohort.pointer_field.vacuum()
    field = cohort.pointer_field
    x, z, p = cohort.pointer_vacuum
    e = cohort.kicks[:, [i, j]].copy()
    b = np.zeros((cohort.chart.F, 2))
    dq = b.copy()
    phases = np.zeros((2, len(cohort.seams)))
    for _ in range(count):
        phases += e[cohort.seams].T * cohort.signs
        e, b = field.step(e, b)
        dq += field.h * b
    phases *= field.h / 18
    phi = b * field.A[:, None]
    cross = phi.T @ z @ dq
    covariance = (phi.T @ x @ phi - cross - cross.T + dq.T @ p @ dq) / 18
    require(np.linalg.eigvalsh(covariance)[0] >= -1e-12, "positive vacuum covariance")
    require(abs(phases[0, j] - phases[1, i]) < 1e-10, "phase reciprocity")
    return phases, covariance


def pointer_tables(cohort, i, j, count, *, suppress=False, unread=True):
    """Contract the two pointer flags on pairs of histories. No density API."""
    phases, covariance = field_overlap(cohort, i, j, count)
    local = phases[0, i] / 2, phases[1, j] / 2
    chi = 0.0 if suppress else phases[0, j]
    spectators = np.delete(phases, [i, j], axis=1) if unread else phases[:, :0]
    # The normalized environmental overlap for each pair of histories.
    overlap = {}
    for a, b in WORDS:
        for c, d in WORDS:
            k = np.array([a - c, b - d])
            offsets = k @ spectators / 2
            angle = k @ local + (a * b - c * d) * chi + offsets.sum()
            overlap[a, b, c, d] = np.exp(-k @ covariance @ k / 2 - 1j * angle) * np.cos(offsets).prod()

    # <pointer sign | word> with the singlet sign absorbed into word 1.
    def amplitude(axis, sign, bit):
        if axis == "Z":
            return int(sign == (-1)**bit)
        return (sign * (1j if axis == "Q" else 1))**bit / np.sqrt(2)

    result = {}
    for x, y in settings():
        row = []
        for s, t in SIGNS:
            amp = {(a, b): amplitude(x, s, a) * amplitude(y, t, b) for a, b in WORDS}
            prob = sum(amp[a, b] * amp[c, d].conjugate() * f
                       for (a, b, c, d), f in overlap.items()) / 4
            require(abs(prob.imag) < 1e-12, "real pointer probability")
            row.append(float(prob.real))
        result[x + y] = row
    check_marginals(result, phases, covariance, i, j, suppress, unread)
    return result


def check_marginals(rows, phase, covariance, i, j, suppress, unread):
    for side, self_index, other in [(0, i, j), (1, j, i)]:
        shifts = np.delete(phase[side], self_index)
        if suppress:
            shifts = np.delete(phase[side], [self_index, other])
        if not unread:
            shifts = np.array([] if suppress else [phase[side, other]])
        f = np.cos(shifts / 2).prod()
        angle = (phase[side, self_index] + shifts.sum()) / 2
        visibility = np.exp(-covariance[side, side] / 2) * f
        expected = {"X": (1 + visibility * np.cos(angle)) / 2,
                    "Q": (1 + visibility * np.sin(angle)) / 2, "Z": .5}
        for key, row in rows.items():
            plus = sum(value for signs, value in zip(SIGNS, row) if signs[side] == 1)
            require(abs(plus - expected[key[side]]) < 1e-10, "single-owner source marginal")
            require(min(row) >= -1e-12 and abs(sum(row) - 1) < 1e-12, "complete pointer row")


def table_distance(left, right):
    return max(abs(a - b) for key in left for a, b in zip(left[key], right[key]))


def mixture_tables(phase, covariance):
    """Independent Gauss–Hermite integration of an isolated separable control."""
    nodes, weights = np.polynomial.hermite.hermgauss(16)
    lam, v = np.linalg.eigh(covariance)
    angles = np.array(list(itertools.product(nodes, repeat=2))) @ (v * np.sqrt(2 * np.maximum(lam, 0))).T
    angles += phase
    w = np.outer(weights, weights).ravel() / np.pi
    means = {"X": np.cos(angles), "Q": np.sin(angles), "Z": np.zeros_like(angles)}
    return {x + y: [float(w @ ((1 + s * means[x][:, 0]) * (1 + t * means[y][:, 1])) / 4)
                    for s, t in SIGNS] for x, y in settings()}


def geometry_controls(cohort, i, j, n, protocol):
    from study import collider, diagnostics, reduce_pair

    md = collider(cohort.root, "model")
    first, term, before = md.first_cross_terms(cohort.chart, cohort.seams, cohort.signs, [i], [j], n)
    require(first[0] > 1 and before[0] == 0, "integer causal cone control")
    bridge = next(k for k, s in enumerate(cohort.seams) if cohort.chart.bridge[s])
    results = {}
    for key, a, b, count in (("pre_contact", i, j, int(first[0]) - 1),
                             ("bridge", i, bridge, min(cohort.tips[i], cohort.tips[bridge])),
                             ("count_zero", i, j, 0)):
        phase, cov = field_overlap(cohort, a, b, count)
        require(abs(phase[0, b]) < 1e-12, key + " zero interaction")
        if key == "bridge":
            require(abs(cov[0, 1]) < 1e-12, "bridge cross covariance")
        actual = pointer_tables(cohort, a, b, count, unread=False)
        mixture = mixture_tables([phase[0, a] / 2, phase[1, b] / 2], cov)
        error = table_distance(actual, mixture)
        w = float(expected_score(actual, coefficients(protocol)))
        require(error < 1e-10 and w >= -1e-10, key + " separable mixture")
        # Also compare the full cohort's PPT, keeping spectator factors.
        gram = np.zeros_like(phase)
        gram[:, [a, b]] = cov / 2
        full = diagnostics(reduce_pair(gram, phase, a, b), protocol)
        require(full["w"] >= -1e-10 and full["ppt_min"] >= -1e-10, key + " full cohort control")
        results[key] = {"A": cohort.pairs[a]["owners"], "B": cohort.pairs[b]["owners"], "count": count,
                        "cross_covariance": float(cov[0, 1]), "mixture_max_difference": error,
                        "isolated_w": w, "full_cohort_w": full["w"], "full_cohort_ppt_min": full["ppt_min"]}
    results["first_mutual_phase_count"] = int(first[0])
    results["first_exact_kick_inner_product"] = str(term[0])
    return results


def source_bay_check(root):
    """Execute the pinned isolated-bay source, with no registered-level census."""
    script = """
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const docs = pathToFileURL(process.argv[1] + '/docs/LSS/');
const {strictOnlyBay, certifyBay, certifyStrict} = await import(new URL('bay-census.js', docs));
const kernel = (await WebAssembly.instantiate(readFileSync(new URL('engine/lss.wasm', docs)))).instance.exports;
const result = {};
for (const orientation of ['double_to_vacancy', 'vacancy_to_double']) {
  const b = strictOnlyBay({kernel, orientation});
  const checks = certifyStrict(b);
  if (!checks || checks.some(x => !x.pass)) throw Error(JSON.stringify(checks?.filter(x => !x.pass)));
  result[orientation] = {identities: checks.length, instrument: certifyBay(b)};
}
console.log(JSON.stringify(result));
"""
    out = subprocess.check_output(["node", "--input-type=module", "-e", script, str(root.resolve())], text=True)
    return json.loads(out)


def oscillator_check(root):
    return json.loads(subprocess.check_output(
        [sys.executable, "-B", str(Path(__file__).resolve()), str(root.resolve())], text=True, env=os.environ | {"OPENBLAS_NUM_THREADS": "1"}))


def oscillator_trial(root, cutoff):
    """Explicit field evolution and sequential projective pointer readbacks."""
    sys.path.insert(0, str(root / "science/pair_field"))
    import chart as ch
    from validate import Brute, closed_single
    from model import Field
    sys.path.pop(0)
    from study import AXES, KAPPA

    chart = ch.handmade("tetra_cut")
    seams = [ch.seam_between(chart, 0, 2)[0], ch.seam_between(chart, 1, 3)[0], ch.seam_between(chart, 0, 1)[0]]
    signs = np.array([3, -3, 3])
    kicks = np.zeros((chart.S, 3))
    kicks[seams, range(3)] = signs
    field = Field(chart)
    cohort = SimpleNamespace(root=root, chart=chart, kicks=kicks, seams=seams, signs=signs,
                             pointer_field=field, pointer_vacuum=field.vacuum())
    count = 4
    br = Brute(chart, kicks.T, KAPPA, N=cutoff)
    single = Brute(chart, [kicks[:, 0]], KAPPA, N=cutoff).single(count)["p"]
    single_ref = closed_single(field, kicks[:, 0], KAPPA, count)[0]
    br_w = br.W
    dims = (4, br.dim)
    blocks = []
    for c in (0, 1):
        block = []
        for a, b in WORDS:
            words = (a, b, c)
            ket = br.vac
            for w, u in zip(words, br_w):
                if w:
                    ket = u @ ket
            u = br.UB @ br.electric(br.DG @ words)
            block.append(np.linalg.matrix_power(u, count) @ ket / np.sqrt(8))
        blocks.append(np.array(block))

    def apply(block, side, axis, sign):
        # K = D_side P_sign D_side^*. The flag/copy/reset writes sign
        # and leaves precisely this unnormalized selective state.
        undo = [br_w[side].conj().T @ ket if word[side] else ket for word, ket in zip(WORDS, block)]
        proj = (np.eye(2) + sign * AXES[axis]) / 2
        op = np.kron(proj, np.eye(2)) if side == 0 else np.kron(np.eye(2), proj)
        out = op @ np.array(undo).reshape(dims)
        return np.array([br_w[side] @ ket if word[side] else ket for word, ket in zip(WORDS, out)])

    order_error, norm_error = 0.0, 0.0
    rows = {}
    for x, y in settings():
        row = []
        for s, t in SIGNS:
            ab = [apply(apply(block, 0, x, s), 1, y, t) for block in blocks]
            ba = [apply(apply(block, 1, y, t), 0, x, s) for block in blocks]
            order_error = max(order_error, np.max(abs(np.array(ab) - np.array(ba))))
            row.append(float(sum(np.vdot(ket, ket).real for ket in ab)))
        rows[x + y] = row
        norm_error = max(norm_error, abs(sum(row) - 1))
    deviation = table_distance(rows, pointer_tables(cohort, 0, 1, count))
    return rows, {"pointer_max_difference": deviation, "order_max_amplitude_difference": float(order_error),
                  "normalization_max_difference": norm_error, "single_X_Q_max_difference": float(abs(single-single_ref).max()),
                  "vacuum_step_residual": br.vacuum_residual()}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    low, low_checks = oscillator_trial(root, 18)
    high, high_checks = oscillator_trial(root, 26)
    truncation = table_distance(low, high)
    require(max(high_checks.values()) < 2e-8 and truncation < 2e-6, "restricted oscillator convergence")
    print(json.dumps({"chart": "tetra_cut", "count": 4, "cutoffs": [18, 26], "low": low_checks,
                      "high": high_checks, "truncation_max_difference": truncation}))
