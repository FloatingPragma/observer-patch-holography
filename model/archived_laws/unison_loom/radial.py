"""Supplementary constant loop magnitude test, conditional on the recorded design."""
import json
from pathlib import Path

import numpy as np

from ..unison_dwell.read import receive
from .reader import replay

HERE = Path(__file__).parent
LAMBDA = 1/150
MAXIMUM = np.array([9., 4.])  # squared traces on the 3 and 2 blocks


def squared(pair):
    """Two simultaneous complex loop readings, in trace units."""
    return pair[..., ::2]**2 + pair[..., 1::2]**2


def log_mgf(d, m):
    """Centered squared radius of a Gaussian pair with covariance 3 I."""
    if np.any(6*d >= 1):
        raise ValueError("outside moment domain")
    return -np.log1p(-6*d) - 6*d + 6*m*d*d/(1-6*d)


def statistics(predicted, measured):
    """Only the recorded design and supplied model determine the weights."""
    if predicted.shape != measured.shape or predicted.ndim != 3 or predicted.shape[2] != 4:
        raise ValueError("expected two trace pairs per write and corner")
    p = squared(predicted)
    y = squared(measured)
    if not len(p):
        return np.zeros((4, 2))
    if np.any(p > MAXIMUM+1e-9) or not (np.isfinite(p).all() and np.isfinite(y).all()):
        raise ValueError("invalid trace")
    w = p-p.mean(axis=0)
    y = y-y.mean(axis=0)
    # All four statistics add across independent runs. Center within run and face.
    return np.stack([x.sum(axis=(0, 1)) for x in
                     (w*y, w*w, w*w*(36+12*p), log_mgf(LAMBDA*w, MAXIMUM))])


def score(stats):
    out = {}
    for label, (cross, norm, var, bound) in zip(("three", "two"), stats.T, strict=True):
        out[label] = dict(slope=float(cross/norm) if norm else None,
                          se=float(np.sqrt(var)/norm) if norm else None,
                          log_e=float(LAMBDA*cross-bound))
    return out


def run():
    book = json.loads((HERE / "manifest.json").read_bytes())
    rows = {}
    for key, item in book.items():
        info, tape, signs, receipts = receive(HERE / "records" / key)
        if receipts != item["receipts"]:
            raise ValueError("different archive")
        z = tape["lo"]-tape["hi"]
        inputs = dict(lo=z, hi=np.zeros_like(z))
        pred = replay(info, inputs, signs != 0, stop=24)["loop"]
        data = statistics(pred, tape["rate"][:len(pred)])
        rows[key] = dict(sha=receipts[0]["active_sha256"], writes=len(pred),
                         pairs_per_block=int(np.prod(pred.shape[:2])), stats=data.tolist(),
                         scores=score(data))
    def pool(names):
        return score(np.sum([rows[k]["stats"] for k in names], axis=0))
    a = [k for k in rows if k.startswith("L1-")]
    b = [k for k in rows if k.startswith("L2-")]
    longest = max(b, key=lambda k: book[k]["writes"])
    return dict(trials=rows, slope_parameter=LAMBDA, L1=pool(a), L2=pool(b),
                longest=longest, shorter=pool([k for k in b if k != longest]))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
