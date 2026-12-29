"""Use the stationary component of the same delivered wave as a gain reference."""
from hashlib import sha256
import json
from math import log1p
from pathlib import Path
import sys

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .detector import clocks, opposite, unpack, verdict
from .panel import REFERENCE_COUNT, REFERENCE_START
from .phase import channel, modes, rotate
from .reader import paired_blocks


def stationary(edge):
    """Integer certificate for the orthogonal projection onto the fixed space."""
    m = len(edge)
    if m != 240 or not np.array_equal(edge, opposite(contacts(80))):
        raise ValueError("Require the surveyed 80-home chart")
    # D maps home values to directed differences. Removing its range leaves cycles.
    lift = np.repeat(np.eye(80), 3, axis=0)
    d = lift-lift[edge]
    fixed = (np.eye(m)-np.eye(m)[edge])/2 + 1/m - d @ np.linalg.pinv(d.T @ d) @ d.T
    scale = 369600
    p = np.rint(scale*fixed).astype(np.int64)
    if (np.max(np.abs(p)) > scale or not np.array_equal(p.T, p)
            or np.any(p @ p != scale*p) or np.any(rotate(p, edge) != 3*p)
            or np.trace(p) != 42*scale):
        raise ValueError("Invalid fixed projection")
    return p, scale


def compare(edge, x, b):
    """One unlabeled pair of panels. Always compare against step four."""
    if (x.ndim != 2 or x.shape != b.shape or not len(x) or x.shape[1] != len(edge)
            or not np.isin(x, (-1, 1)).all() or not np.isin(b, (-1, 1)).all()):
        raise ValueError("Require one sign per measured slot")
    p, scale = stationary(edge)
    a = ((x.astype(np.int64) @ p)*b).sum(axis=1)/(42*scale)
    z = sum(channel(edge, mode, x, b)[1][4] for mode in modes(edge))/24
    c = 17/81
    y = z-c*a
    v = 1.8*(1/24+c*c/42)
    f = np.maximum(-1., .55*y)
    evidence = np.log1p(f+f*f/2).sum() - len(y)*log1p(.55**2*v/2)
    return dict(reference=round(float(a.mean()), 8), rotating=round(float(z.mean()), 8),
                contrast=round(float(y.mean()), 8), log_product=round(float(evidence), 6))


def readings(directory):
    survey = Path(__file__).with_name("survey.jsonl").read_text().splitlines()
    record, = (r for r in map(json.loads, survey) if r["n"] == 80)
    edge = np.array(record["edge"])
    if not np.array_equal(edge, opposite(contacts(80))):
        raise ValueError("Different survey")
    digest, packets = sha256(), sha256()
    pairs = []
    for block in paired_blocks(directory, REFERENCE_START, REFERENCE_COUNT, 80, 102, False):
        digest.update(block["digest"].tobytes())
        packets.update(block.tobytes())
        reverse, positive = (unpack(block["words"][:, arm], edge) for arm in (0, 1))
        if (np.any(reverse[:, :, 0] != positive[:, :, 0]) or np.any((reverse ^ positive) & 2)
                or np.any(clocks(reverse, edge, True, False)[-1]
                          != clocks(positive, edge, False, False)[-1])):
            raise ValueError("Unmatched return control")
        pairs.append((verdict(reverse[:, :, 0]), verdict(reverse[:, edge, 1:26:12])))
    x, answers = [np.concatenate(t) for t in zip(*pairs, strict=True)]
    panels = [dict(t=t, **compare(edge, x, answers[:, :, j].copy()))
              for j, t in enumerate((0, 4, 8))]
    return dict(count=len(x), digest=digest.hexdigest(), packets=packets.hexdigest(),
                panels=panels)


if __name__ == "__main__":
    print(json.dumps(readings(Path(sys.argv[1])), indent=2))
