"""Cross-check the Arc step with signed transfers and separate drift fluctuations."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.stats import chi2, t

from . import archive, impulse
from .response import sides

# Two coefficient tests and one precision interval at each of five levels.
RISK = .05 / 15


def factor(matrix, edges):
    """Factor a reciprocal response under the uniform pin and signed difference model."""
    if abs(matrix-matrix.T).max() > 1e-10:
        raise ValueError("nonreciprocal response")
    symmetric = (matrix+matrix.T)/2
    n = matrix.shape[0]
    values, vectors = eigsh(symmetric, k=1, which="SA", v0=np.arange(1., n+1))
    w = vectors[:, 0]*np.sign(vectors[0, 0])
    i, j = edges.T
    weights = -np.asarray(symmetric[i, j]).ravel()
    if values[0] <= 0 or np.any(w <= 0) or np.any(weights <= 0):
        raise ValueError("no positive uniform mode or side conductance")
    c = np.sqrt(weights*w[i]*w[j])[:, None]/w[edges]
    c[:, 1] *= -1
    C = csr_matrix((c.ravel(), edges.ravel(), np.arange(0, edges.size+1, 2)),
                   shape=(len(edges), n))
    remainder = symmetric - C.T @ C
    remainder.setdiag(remainder.diagonal() - values[0])
    if abs(remainder).max() > 1e-10:
        raise ValueError("incomplete side support")
    return C, float(np.sqrt(values[0]))


def select(edges):
    """Greedy independent corners and, separately, edges with no shared endpoint."""
    neighbours = [set() for _ in range(int(edges.max())+1)]
    pairs, used = [], set()
    for k, (i, j) in enumerate(edges):
        neighbours[i].add(j)
        neighbours[j].add(i)
        if i not in used and j not in used:
            pairs.append(k)
            used.update((i, j))
    stars = []
    used.clear()
    for i, adjacent in enumerate(neighbours):
        if i not in used:
            stars.append(i)
            used.update(adjacent)
    return np.array(stars), np.array(pairs)


def readings(C, a, stars, pairs, tape, flux):
    """One pair of writes for the transfer, then one write for the drift."""
    _, rate, pin, drive = np.moveaxis(tape["rate"], -1, 0)
    if np.any(drive) or len(rate) != len(flux):
        raise ValueError("unforced consecutive writes required")
    lo, hi, close = (tape[k] for k in ("lo", "hi", "close"))
    contrast = (lo-hi)/2
    current = C[:, stars].T
    before = np.arange(0, len(rate)-1, 3)
    after = before+1
    d = (rate[after][:, stars]-rate[before][:, stars]
         + (current @ close[before].T).T + a*pin[before][:, stars])
    f = (current @ flux[after].T).T
    drift = (close[2::3, pairs]-(lo[2::3, pairs]+hi[2::3, pairs])/2
             - (C[pairs] @ rate[2::3].T).T)
    return dict(contrasts=contrast.size, power=float(np.sum(contrast**2)),
                transfers=d.size, df=float(np.sum(d*f)), ff=float(np.sum(f*f)),
                dd=float(np.sum(d*d)), drifts=len(drift)), np.sum(drift**2, axis=0)


def transfer(diag, totals):
    size, ff = totals["transfers"], totals["ff"]
    if size <= 2 or ff == 0:
        return None
    estimate = totals["df"]/ff
    scatter = max(0., totals["dd"]-estimate*totals["df"])
    ratio = diag.max()/diag.min()
    radius = t.isf(RISK/2, size-2)*np.sqrt(ratio*scatter/((size-2)*ff))
    return [float(estimate-radius), float(estimate+radius)]


def recoil(norm2, energy, steps, precision, *, risk=RISK):
    """Project the chi-square set for (precision, precision times squared gain)."""
    size = steps*len(energy)
    if not size:
        return None
    low, high = chi2.ppf([risk/2, 1-risk/2], size)
    B = norm2/2
    A = 2+B

    def solve(s, target):
        def difference(v):
            return float(np.sum(energy/(A/s+B*v))-target)

        if difference(0.) <= 0:
            return 0.
        ceiling = 2*np.sum(energy/B)/target
        return float(brentq(difference, 0., ceiling))

    lower, upper = precision
    if np.sum(energy/(A/upper)) < low:
        return []  # Even zero recoil has too little recorded scatter.
    left = solve(lower, high)/upper
    right = solve(upper, low)/lower
    return [float(np.sqrt(left)), float(np.sqrt(right))]


def compare(matrix, edges, samples):
    C, a = factor(matrix, edges)
    stars, pairs = select(edges)
    rows = []
    energy = np.zeros(len(pairs))
    for tape, flux, source in samples:
        result, square = readings(C, a, stars, pairs, tape, flux)
        rows.append(dict(source=source, **result))
        energy += square
    totals = {k: sum(row[k] for row in rows) for k in rows[0] if k != "source"}
    precision = chi2.ppf([RISK/2, 1-RISK/2], totals["contrasts"])/totals["power"]
    norm2 = np.asarray(C[pairs].power(2).sum(axis=1)).ravel()
    return dict(stars=len(stars), pairs=len(pairs), inputs=rows, pin_product=a,
                precision=precision.tolist(), material=transfer(matrix.diagonal()[stars], totals),
                fluctuation=recoil(norm2, energy, totals["drifts"], precision))


def measure(root, level):
    seeds = [s for l, s in archive.RUNS if l == level]
    faces, rates, training = impulse.paired(root, level, seeds[0])
    matrix, fit = impulse.identify(faces, rates[:3*2**level])

    def quiet():
        for seed in seeds[1:]:
            sites, tape, flux, _, source = archive.reports(root, level, seed)
            if not np.array_equal(faces, sites):
                raise ValueError("displaced calibration")
            yield tape, flux, source

    return dict(level=level, training=training, fit=fit, **compare(matrix, sides(faces), quiet()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    levels = []
    for level in range(5):
        row = measure(args.archive, level)
        print(level, row["precision"], row["material"], row["fluctuation"], flush=True)
        levels.append(row)
    result = dict(law="Unison Arc", risk=RISK, levels=levels)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
