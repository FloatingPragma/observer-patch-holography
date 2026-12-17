"""Recover a free return from the first detections at two disjoint patches.

No law, gate, detector efficiency fit or schedule duration enters here.
"""

import json
from itertools import combinations
from math import exp

import numpy as np

from .port_prediction import M, signed
from .registration import HERE, digest

FILE = HERE / "patch_arrivals.json"
ENDS = ("KHZ", "VWT")
STEPS = (0, 1, 2, 3, 5, 8)


def form(p):
    assert p.shape == (81,)
    h = np.diag(p[:9]).astype(complex)
    for k, (i, j) in enumerate(combinations(range(9), 2)):
        mean = (p[i] + p[j]) / 2
        h[i, j] = p[9 + 2 * k] - mean - 1j * (p[10 + 2 * k] - mean)
        h[j, i] = h[i, j].conjugate()
    return h


def decode(team, data):
    picks = np.array([M.index(s) for s in team])
    other = np.delete(np.arange(9), picks)
    p = (signed(data["first"]) + 1) / 2
    e = np.stack([form(a) for a in p.T])
    gram = np.linalg.eigvalsh(e.sum(axis=0))
    out = {
        "misses": data["misses"],
        "loss_bound": 9 * (data["misses"] / 4096 + 0.055),
        "total_spectrum": gram.tolist(),
    }
    if team not in ENDS:
        return out, None, None
    # In an arbitrary common phase convention reconstruct f = C (1,...,1)/3
    # using one coherent output reference. E_r = C_r^* C_r came from
    # first hit tests with no coherent storage.
    g = form((signed(data["reference"]) + 1) / 2)
    f = g[:, 0] / np.sqrt(g[0, 0])
    assert abs(f[0]) > 0.32 and min(abs(f)) > 0.039
    c = (e @ np.ones(9) / 3).conj() / f[:, None].conj()
    assert np.linalg.svd(c, compute_uv=False)[-1] > 0.16
    assert gram[0] > 0.0261
    # Row phases cancel. On the complement of the patch the shift
    # from the first two triples to the last two determines QF.
    a = np.zeros((9, 9), complex)
    a[other] = np.linalg.solve(c[:6, other], c[3:])
    assert np.linalg.svd(c[:6, other], compute_uv=False)[-1] > 0.16
    assert abs(a @ a.conj().T - np.eye(9)[other].T @ np.eye(9)[other]).max() < 1e-6
    inv = np.linalg.inv(c)
    inputs = {}
    for name, counts in data["unknown"].items():
        y = form((signed(counts) + 1) / 2)
        inputs[name] = inv @ y @ inv.conj().T
    out["first_three_least"] = np.linalg.svd(c, compute_uv=False)[-1]
    out["shift_least"] = np.linalg.svd(c[:6, other], compute_uv=False)[-1]
    return out, a, inputs


def power_readings(f, x):
    yy = []
    for k in STEPS:
        u = np.linalg.matrix_power(f, k)
        yy.append((u @ x @ u.conj().T).diagonal().real.tolist())
    return np.array(yy)


def joined(bank):
    a, b = [bank[name][1] for name in ENDS]
    first = [M.index(t) for t in ENDS[0]]
    common = [M.index(t) for t in M if all(t not in n for n in ENDS)]
    f = a.copy()
    f[first] = b[first]
    assert np.linalg.norm(f.conj().T @ f - np.eye(9), 2) < 1e-6
    return f, np.linalg.norm(a[common] - b[common], 2)


def make():
    data = json.loads(FILE.read_bytes())
    assert (
        data["attempts"] == 2**66
        and data["trials"] == 4096
        and data["block"] == 18
        and data["order"] == M
    )
    bank = {t: decode(t, d) for t, d in data["teams"].items()}
    f, err = joined(bank)
    results = {}
    for team in ENDS:
        rows = bank[team][2]
        results[team] = {
            name: power_readings(f, r).tolist() for name, r in rows.items()
        }
    # A phase on first detection is invisible on this patch alone.
    # Change it on all three rows, then return the charge to the network.
    changed = f.copy()
    changed[[M.index(l) for l in ENDS[0]]] *= -1
    alt = {n: power_readings(changed, r).tolist() for n, r in bank[ENDS[0]][2].items()}
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input_sha256": digest(FILE),
        "loss_failure": 3 * exp(-2 * 4096 * 0.055**2),
        "teams": {t: x[0] for t, x in bank.items()},
        "overlap": err,
        "return_real": f.real.tolist(),
        "return_imag": f.imag.tolist(),
        "sweeps": list(STEPS),
        "predictions": results,
        "one_patch_alternative": alt,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
