"""A free return and arbitrary charge comparisons from classical arrival journals.

Take only the first-detection counts of the 81 standards per group. Each
unknown launch supplies five phase settings per group. No output coherence,
time-bin interference, reference capture, gate, launch or fitted response.
"""

import json
from collections import deque
from itertools import combinations
from math import exp

import numpy as np

from .patch_transfer import ENDS, STEPS, M, form, power_readings
from .port_prediction import signed
from .registration import HERE, digest


def rows(team, first):
    e = np.stack([form(p) for p in ((signed(first) + 1) / 2).T])
    c = []
    for a in e:
        i = np.argmax(a.diagonal().real)
        x = np.sqrt(a[i, i].real)
        assert x > 0.26
        c.append(a[i] / x)
    c = np.array(c)
    p = np.eye(9)[[M.index(j) for j in team]]
    w = np.vstack([p, c[:6] @ (np.eye(9) - p.T @ p)])
    assert np.linalg.svd(w, compute_uv=False)[-1] > 0.16
    return e, c, w


def align(c, w):
    # W F = D C, where D is diagonal of modulus one.
    # W W* and C C* give each relative phase on a nonzero overlap.
    cw = c @ c.conj().T
    ww = w @ w.conj().T
    phase = np.zeros(18, complex)
    phase[4] = 1
    todo = deque([(4, 0)])
    tree = []
    while todo:
        j, h = todo.popleft()
        for i in range(18):
            if i // 9 == j // 9 or phase[i] or abs(cw[i, j]) <= 0.2:
                continue
            assert abs(ww[i, j]) > 0.2 and h < 4
            z = ww[i, j] / cw[i, j]
            phase[i] = phase[j] * z / abs(z)
            todo.append((i, h + 1))
            tree.append([j, i, h + 1])
    if len(tree) != 17:
        raise ValueError("Incomplete phase comparison across reporting groups")
    fit = phase[:, None] * c
    f = np.linalg.solve(w[:9], fit[:9])
    alt = np.linalg.solve(w[9:], fit[9:])
    delta = np.linalg.norm(f - alt, 2)
    assert delta < 1e-6 and np.linalg.norm(f.conj().T @ f - np.eye(9), 2) < 1e-6
    return f, tree, delta


def gram():
    # Orthonormal basis of the traceless Hermitian comparisons.
    e = np.eye(9, dtype=complex)
    for j in range(1, 9):
        yield np.diag((e[:j].sum(axis=0) - j * e[j]) / np.sqrt(j * (j + 1)))
    for i, j in combinations(range(9), 2):
        z = np.outer(e[i], e[j])
        yield (z + z.T) / np.sqrt(2)
        yield 1j * (z - z.T) / np.sqrt(2)


def tests(e, words):
    parts = []
    for word in words:
        v = 1j ** np.array(list(map(int, word)))
        parts.extend(v.conj()[None, :, None] * e * v[None, None, :])
    return np.array(parts)


def infer(first, obs):
    data = [rows(t, first[t]) for t in ENDS]
    e, c, w = map(np.vstack, zip(*data, strict=True))
    f, tree, delta = align(c, w)
    probes = tests(e, obs["phase_words"])
    base = np.stack(list(gram()))
    mat = np.einsum("rij,kji->rk", probes, base).real
    offset = np.trace(probes, axis1=1, axis2=2).real / 9
    least = np.linalg.svd(mat, compute_uv=False)[-1]
    assert mat.shape == (90, 80) and least > 0.0038
    out = {}
    for label, trial in obs["observations"].items():
        counts = np.hstack([np.array(trial[t])[:, :9] for t in ENDS])
        assert counts.shape == (5, 18) and all(
            np.all(np.sum(trial[t], axis=1) == 2**52) for t in ENDS
        )
        p = counts.ravel() / 2**52
        z = np.linalg.lstsq(mat, p - offset, rcond=None)[0]
        assert abs(mat @ z + offset - p).max() < 8e-8
        x = np.eye(9) / 9 + np.einsum("k,kij->ij", z, base)
        out[label] = power_readings(f, x).tolist()
    return {
        "phase_tree": tree,
        "difference": delta,
        "least": least,
        "free_real": f.real.tolist(),
        "free_imag": f.imag.tolist(),
        "predictions": out,
    }


def make():
    file = HERE / "patch_arrivals.json"
    raw = json.loads(file.read_bytes())
    source = HERE / "patch_journals.json"
    rec = json.loads(source.read_bytes())
    assert rec["attempts"] == 2**52 and raw["attempts"] == 2**66
    assert (
        raw["manifest_sha256"] == rec["manifest_sha256"]
        and raw["order"] == rec["order"] == M
    )
    first = {t: raw["teams"][t]["first"] for t in ENDS}
    return {
        "manifest_sha256": rec["manifest_sha256"],
        "source": digest(source),
        "calibration": digest(file),
        "sweeps": list(STEPS),
        "journal_failure": 2 * 600 * exp(-(2**53) * (8e-8 - 1e-12) ** 2),
        **infer(first, rec),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
