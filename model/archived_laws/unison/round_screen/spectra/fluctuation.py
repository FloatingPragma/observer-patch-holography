"""Signed fluctuation readings and their conditional finite-instrument errors."""
from itertools import combinations_with_replacement
import argparse
import json
from math import pi
from pathlib import Path

import numpy as np

from ... import covariance
from .. import bands, geometry, latitude, receive
from .campaign import RUNS

OUTPUT = Path(__file__).with_suffix(".json")
WIDTH = bands.WIDTH
PREFIX = bands.PREFIX


def _blocks(surface, projected):
    k, y, p, z, d, launches = projected
    if np.any(launches):
        raise ValueError("requires no pulse")
    starts = np.arange(PREFIX, len(p) - WIDTH + 1, WIDTH)
    if not len(starts):
        raise ValueError("no complete held blocks")
    args = k, y, p, z, d, starts, bands.H
    x, v, a, b, c = covariance._prefix(*args, bands.S)
    residual = covariance._residual(*args, x, v, 1, width=WIDTH)
    W, noise, w, _ = covariance._instrument(k, bands.H, bands.S, width=WIDTH)
    axes = np.einsum("kij,bkj->bki", W, residual)
    raw = np.sum(axes**2, axis=2)
    q = raw - np.trace(noise, axis1=1, axis2=2)
    # Covariance of the two fitted opening axes including all recoil noise.
    aa = a*w + noise[:, 0, 0]
    bb = b/w + noise[:, 1, 1]
    cc = c + noise[:, 0, 1]
    var = 2*(aa**2 + bb**2 + 2*cc**2)
    gain = pi*surface.radius*bands.SPEED / (bands.CELL*surface.area.sum()*w)

    def sum_groups(values):
        return np.stack([values[:, g].sum(axis=1) for g in bands.groups()], axis=1)

    return dict(starts=(starts+1).tolist(),
                measured=sum_groups((1+q)*gain).tolist(),
                expected=sum_groups((1+a*w+b/w)*gain).tolist(),
                variance=sum_groups(var*gain**2).tolist(),
                ordering=sum_groups(gain[None])[0].tolist(),
                noise=sum_groups((gain*np.trace(noise, axis1=1, axis2=2))[None])[0].tolist())


def acquire(root):
    records = []
    previous = system = None
    for level, seed in RUNS:
        log, tape, receipts = receive.both(seed, folder=Path(root)/f"L{level}-{seed}")
        if log["level"] != level or np.any(tape["rate"][:, :, 3]):
            raise ValueError("wrong settlement or launched pulse")
        if 0 in log["final_loads"] and 2 in log["final_loads"]:
            raise ValueError("unsettled loads")
        record = dict(level=level, seed=seed, passes=log["passes"], receipts=receipts)
        if level >= 3:
            if previous != log["faces"]:
                surface = geometry.chart(log["faces"])
                system = bands.modes(surface)
                previous = log["faces"]
            record.update(_blocks(surface, bands.project(log, tape, surface, system)))
            record["delta"] = bands.H*bands.SPEED/surface.radius
        else:
            record["reason"] = "outside levels 3 and 4"
        records.append(record)
        print(level, seed, log["passes"], flush=True)
        del tape
    return records


# Index monomials by sorted tuples of input degrees. Dropping an index always
# stays in this list. Each new block supplies at most one factor in a product.
TERMS = [t for order in range(5)
         for t in combinations_with_replacement(range(5), order) if sum(t) <= 4]


def _products(samples, mean, variance):
    """Return all distinct-block products and their exact conditional moments."""
    samples = np.asarray(samples, dtype=float)
    if (samples.ndim != 2 or samples.shape[1] != 5 or len(samples) < 4
            or np.shape(mean) != samples.shape or np.shape(variance) != samples.shape
            or not np.isfinite([samples, mean, variance]).all() or np.min(variance) < 0):
        raise ValueError("need four finite blocks and five bands")
    size = len(TERMS)
    D = np.zeros((5, size, size))
    for i, t in enumerate(TERMS):
        for j in set(t):
            past = list(t)
            past.remove(j)
            D[j, i, TERMS.index(tuple(past))] = 1
    I = np.eye(size)
    total = I[0].copy()
    expected = I[0].copy()
    count = I[0].copy()
    cov = np.zeros_like(I)
    # Simultaneously repeat the sum after replacing all data by ones.
    for z, m, v in zip(samples, mean, variance, strict=True):
        count = (I+D.sum(axis=0)) @ count
        total = (I+np.einsum("i,ijk->jk", z, D)) @ total
        A = I+np.einsum("i,ijk->jk", m, D)
        M = D @ (cov + np.outer(expected, expected)) @ D.transpose(0, 2, 1)
        cov = A @ cov @ A.T + np.einsum("i,ijk->jk", v, M)
        expected = A @ expected
    return total/count, expected/count, cov/np.outer(count, count)


def _readers():
    alpha, beta = [np.zeros((len(latitude.LINES), len(TERMS))) for _ in range(2)]
    even, odd = [np.zeros((5, len(TERMS))) for _ in range(2)]
    for order, matrix, radial in ((2, alpha, even), (4, beta, odd)):
        modes, weight, _, _ = latitude._table(order)
        for t, w in zip(modes, weight, strict=True):
            matrix[:, TERMS.index(tuple(sorted(t)))] += w
        for i, (n, ell) in enumerate(latitude.LINES):
            degree = n + order//2 - 1
            if degree < 5:
                radial[degree] += matrix[i]*latitude._radial(degree, ell, pi/6)**2
    gain = np.array([(n+1)*(n+2)-ell*(ell+1) for n, ell in latitude.LINES])
    return dict(alpha=alpha, beta=beta, adjacent=beta-gain[:, None]*alpha,
                even=even, odd=odd, same=even+odd, reflected=even-odd)


def evaluate(records):
    if not records or len(set(r["level"] for r in records)) != 1:
        raise ValueError("do not pool different levels")
    if len(set(r["receipts"]["first"]["active_sha256"] for r in records)) != len(records):
        raise ValueError("duplicate history")
    if any(r["receipts"]["first"]["active_sha256"] != r["receipts"]["last"]["active_sha256"]
           or r["delta"] != records[0]["delta"] for r in records):
        raise ValueError("inconsistent receipt or clock")
    data, mean, variance = (np.concatenate([r[key] for r in records])
                            for key in ("measured", "expected", "variance"))
    def offset(key):
        return np.concatenate([np.broadcast_to(r[key], np.shape(r["measured"]))
                               for r in records])
    value, target, cov = _products(data, mean, variance)
    controls = {}
    for key, z in (("no_ordering", data-offset("ordering")),
                   ("no_noise_subtraction", data+offset("noise")),
                   ("no_uniform", data*np.array([0, 1, 1, 1, 1]))):
        controls[key] = _products(z, mean, variance)[0]
    result = dict(level=records[0]["level"], blocks=len(data),
                  delta=records[0]["delta"], degrees=list(range(5)),
                  angular_lines=[list(pair) for pair in latitude.LINES],
                  negative_blocks=(data < 0).sum(axis=0).tolist())
    elementary = np.eye(len(TERMS))[[TERMS.index((i,)) for i in range(5)]]
    for name, reader in dict(elementary=elementary, **_readers()).items():
        result[name] = dict(
            measured=(reader@value).tolist(), finite=(reader@target).tolist(),
            instrument_sd=np.sqrt(np.maximum(0, np.diag(reader@cov@reader.T))).tolist(),
            quiet=reader.sum(axis=1).tolist(),
            **{k: (reader@v).tolist() for k, v in controls.items()},
        )
    return result


def audit(records):
    return dict(inputs=records, levels=[evaluate([r for r in records if r["level"] == level])
                                         for level in (3, 4)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    report = audit(acquire(args.root))
    OUTPUT.write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")
