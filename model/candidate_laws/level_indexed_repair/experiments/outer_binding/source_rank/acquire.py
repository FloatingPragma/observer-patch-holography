"""Measure the interaction difference on a seven-dimensional aperture, including both quadratures."""

import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
BASE = run_path(str(LAW / "experiments/energy_closure/free_modes/acquire.py"))
SITES = np.array([2, 4, 8, 16, 32, 64, 128])
G = 2**23 - 1


def readings():
    r, p, hop = BASE["PULSE"]["original_radial"]()
    n = len(r)
    free = diags(
        [hop, np.full(n, -2 * hop), hop], [-1, 0, 1], shape=(n, n), format="csr"
    )
    potential = p - 1 / r**2 + 2 * hop
    central = free + diags(potential, format="csr")
    basis = np.eye(len(SITES))
    vectors = list(basis)
    for i, j in combinations(range(len(SITES)), 2):
        for phase in (1, -1, 1j, -1j):
            vectors.append((basis[i] + phase * basis[j]) / np.sqrt(2))
    aperture = np.asarray(vectors).T
    inputs = np.zeros((n, len(vectors)), complex)
    inputs[SITES - 1, :] = aperture
    v = np.sqrt(-potential[SITES - 1]) * 1j ** (np.arange(len(SITES)) % 4)
    projector = -np.outer(v, v.conjugate())
    rows, cols = np.meshgrid(SITES - 1, SITES - 1, indexing="ij")
    one = free + csr_matrix(
        (projector.ravel(), (rows.ravel(), cols.ravel())), shape=(n, n)
    )
    result = {}
    for name, H in (("off", free), ("binding", central), ("one", one)):
        assert np.max(np.ravel(np.abs(H).sum(axis=1))) < 1024
        observations = []
        for delay in (1 / 8192, 1 / 16384):
            advanced = expm_multiply(-1j * delay * H, inputs)
            signal = -np.sum(aperture.conjugate() * advanced[SITES - 1, :], axis=0).imag
            term = inputs.copy()
            check = np.ones(len(vectors), complex)
            for power in range(1, 11):
                term = H @ term * (-1j * delay / power)
                check += np.sum(aperture.conjugate() * term[SITES - 1, :], axis=0)
            assert max(abs(-check.imag - signal)) < 3e-15
            observations.append(np.rint(G * signal).astype(int))
        result[name] = np.column_stack(observations).ravel().tolist()
    return result


def acquire():
    words = readings()
    init = json.loads((BASE["CH"] / "books.json").read_text())["arms"]
    result = {}
    for lv in (4, 202):
        (c,) = [
            a["books"] for a in init if a["label"] == "original" and a["level"] == lv
        ]
        result[str(lv)] = {
            name: BASE["PULSE"]["capture"](lv, w, c) for name, w in words.items()
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Seven localized work trials and four phases for every pair reacquired on both mounts."
    )
