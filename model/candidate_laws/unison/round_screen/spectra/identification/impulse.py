"""Identify the reciprocal response from matched rate readings without a round chart."""

import argparse
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

from ... import geometry
from . import archive, flight
from .response import sides


def paired(root, level, seed):
    faces, bundle, signs, pulse = flight.delivery(root, level, seed)
    quiet, tape, _, hands, info = archive.reports(root, level, seed)
    if (faces != quiet or not np.array_equal(signs, hands)
            or pulse["receivers"] != info["receivers"] or pulse["writes"] != info["writes"]):
        raise ValueError("unmatched observer histories")
    drive = bundle[..., 3]
    source = faces[0][0]
    if np.count_nonzero(drive) != 1 or drive[0, source] <= 0:
        raise ValueError("one positive launch at the first corner required")
    response = (bundle[..., 1] - tape["rate"][..., 1])/drive[0, source]
    return np.asarray(faces), response, dict(pulse=pulse, quiet=info, drive=float(drive[0, source]))


def labels(faces):
    """Tie coefficients by contact distances. The two orientations remain free."""
    edges = sides(faces)
    n = isqrt(len(faces)//20)
    p, _ = geometry._labels(np.asarray(faces), edges, n)
    i, j = np.vstack([edges, edges[:, ::-1]]).T

    def groups(keys):
        return np.unique(np.sort(keys, axis=1), axis=0, return_inverse=True)[1].ravel()

    return groups(p), groups((n+1)*p[i]+p[j]), i, j


def identify(faces, rates):
    """Fit the independent rows of the local second-difference equation."""
    group, kind, i, j = labels(faces)
    if rates.shape[1] != len(group) or len(rates) < 2:
        raise ValueError("missing corners or consecutive reports")
    now = rates[:-1]
    observed = 2*now - rates[1:] - np.concatenate([rates[:1], now[:-1]])
    diagonal = np.empty(len(group))
    transfer = np.empty(len(i))
    stats = []
    for k in np.unique(group):
        idx = np.flatnonzero(group == k)
        sel = np.flatnonzero(group[i] == k)
        classes, cols = np.unique(kind[sel], return_inverse=True)
        design = np.zeros((len(idx), len(now), len(classes)+1))
        design[:, :, 0] = now[:, idx].T
        slots = np.searchsorted(idx, i[sel])
        np.add.at(design.transpose(0, 2, 1), (slots, 1+cols), now[:, j[sel]].T)
        design = design.reshape(-1, len(classes)+1)
        rhs = observed[:, idx].T.ravel()
        coef, _, rank, singular = np.linalg.lstsq(design, rhs, rcond=1e-10)
        if rank != len(coef):
            raise ValueError("unresolved direction in local response")
        diagonal[idx] = coef[0]
        transfer[sel] = coef[1+cols]
        stats.append((rank, singular[-1], np.max(np.abs(design @ coef - rhs))))
    pos = np.arange(len(group))
    matrix = csr_matrix((np.r_[diagonal, transfer], (np.r_[pos, i], np.r_[pos, j])))
    rows, least, error = np.array(stats).T
    return matrix, dict(coefficients=int(rows.sum()), least=float(least.min()),
                        error=float(error.max()), asymmetry=float(abs(matrix-matrix.T).max()))


def propagate(matrix, initial, length):
    """Response to one opening impulse or to several independent test inputs."""
    previous = current = initial
    out = []
    for _ in range(length):
        out.append(current)
        previous, current = current, 2*current - previous - matrix @ current
    return np.asarray(out)


def frequencies(matrix):
    """Check the symmetric part after estimating both directed coefficients."""
    symmetric = (matrix + matrix.T)/2
    values, modes = eigsh(symmetric, k=5, which="SA", v0=np.arange(1., matrix.shape[0]+1))
    w = modes[:, 0]*np.sign(modes[0, 0])
    off = symmetric.copy()
    off.setdiag(0.)
    if np.any(w <= 0) or off.max() > 0 or values[0] <= 0 or values[-1] >= 4:
        raise ValueError("no resolved positive low oscillator")
    ratios = (symmetric @ w)/w
    return dict(angle=(2*np.arcsin(np.sqrt(values)/2)).tolist(),
                bounds=[float(ratios.min()), float(ratios.max())],
                residual=float(np.max(abs(symmetric @ modes - modes*values))))


def replay(root):
    levels = []
    for level in range(5):
        count = 3*2**level
        seeds = [s for l, s in archive.RUNS if l == level]
        faces, rates, training = paired(root, level, seeds[0])
        if len(rates) < count:
            raise ValueError("incomplete calibration")
        matrix, fit = identify(faces, rates[:count])
        source = faces[0, 0]
        launch = np.zeros(rates.shape[1])
        launch[source] = 1.
        forecast = propagate(matrix, launch, len(rates))
        tail = float(np.max(abs(forecast[count:] - rates[count:])))
        edges = sides(faces)
        difference = rates[:, edges[:, 0]] - rates[:, edges[:, 1]]
        tied = int(np.sum(np.max(abs(difference), axis=0) < 1e-10))
        tests = []
        for seed in seeds[1:]:
            sites, comparison, info = paired(root, level, seed)
            if not np.array_equal(sites, faces):
                raise ValueError("changed reporting addresses")
            prediction = propagate(matrix, launch, len(comparison))
            tests.append(dict(**info, error=float(np.max(abs(prediction-comparison)))))
        levels.append(dict(level=level, prefix=count, training=training, fit=fit, tail=tail,
                           tied=tied, oscillator=frequencies(matrix), comparisons=tests))
    return dict(law="Unison Arc", release=archive.PULSE, unforced=archive.QUIET, levels=levels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
