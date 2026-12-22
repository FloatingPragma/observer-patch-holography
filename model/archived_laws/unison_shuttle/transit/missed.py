"""Can a next-write corner respond where the ordered contacts cannot carry a bit?"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm

from ...chime import sphere
from ..cycles import paths, prices
from . import surveys

HERE = Path(__file__).parent
CUTOFF = norm.isf(0.01 / 8)


def reached(lab, sources):
    """Earliest informed position in each local list, -1 at a source."""
    when = np.full(len(lab), 3, dtype=int)
    when[sources] = -1
    queue = sources.tolist()
    while queue:
        i = queue.pop()
        for j in lab[i, when[i] + 1 :]:
            if when[j] <= 0:
                continue
            a, b, _ = lab[j]
            pos = 0 if i == a else (1 if i == b else 2)
            if when[j] > pos:
                when[j] = pos
                queue.append(j)
    return when < 3


def alternative(mesh, peers, loads, close, choices):
    """Change only the indicated terminal winners in the ordering calculation."""
    flipped = loads.copy()
    mask = np.flatnonzero(choices)
    low, high = mesh.pair[mask].T
    sources = np.concatenate((low, high))
    assert len(np.unique(sources)) == len(sources)
    assert np.array_equal(flipped[low] - flipped[high], choices[mask])
    flipped[low], flipped[high] = loads[high], loads[low]
    a, b = mesh.pair.T
    delta = flipped[a] - flipped[b]
    # This is the measured priority under the opposite common sign.
    priority = delta * (close - choices) - abs(delta) / 2
    ordered = np.empty(peers.shape)
    ordered[a, mesh.slot[:, 0]] = priority
    ordered[b, mesh.slot[:, 1]] = priority
    lab = np.take_along_axis(peers, np.argsort(-ordered, axis=1, kind="stable"), axis=1)
    return sources, lab


def mask_and_weight(info, tape):
    mesh, left, right, old, other, new = paths.arrangements(info, tape["lab"])
    signs = 2 * new - old - other
    active = (left == 2) & (right == 2) & ((old + other) % 2 == 1)
    selected = np.where(active, signs, 0).astype(np.int8)[1:-1]
    del left, right, old, other, new, active, signs
    B = prices.kick_matrix(mesh)
    ring = B.multiply(np.bincount(B.indices) / 2).tocsr()
    u = np.rint((ring.T @ selected.T).T).astype(np.int16)
    words = sphere._codes(info).reshape(mesh.n, -1, 3)
    loads = (words[:, 1:-1, 2].T // 3 % 3).astype(np.int8)
    faces = np.array(info["faces"])
    peers = np.array(info["partners"])
    misses = np.zeros(u.shape, bool)
    for t in np.flatnonzero(np.any(selected, axis=1)):
        sources, alt = alternative(
            mesh, peers, loads[t], tape["close"][t + 1], selected[t]
        )
        hit = reached(tape["lab"][t + 2], sources)
        alt_hit = reached(alt, sources)
        misses[t, faces[~(hit | alt_hit)].ravel()] = True
    return int(np.count_nonzero(selected)), u, misses & (u != 0)


def log_bet(s):
    slopes = np.r_[1.0, -1.0][:, None] * 2.0 ** (-np.arange(2, 10))
    x = s[:, None, None] * slopes
    factors = np.log(2) - np.logaddexp(0, -2 * x)
    log = np.stack((factors[:63].sum(0), factors.sum(0)))
    return float(logsumexp(log) - np.log(log.size))


def score(raw, u, mask):
    t, v = np.where(mask)
    w = u[t, v].astype(float)
    denom = float(w @ w)
    if not denom:
        raise ValueError("no missed reports")

    def wager(j):
        z = raw[t + j, v] @ np.array([0, 0.4, 0, -0.6])
        return log_bet(np.bincount(t, weights=w * z, minlength=len(mask)))

    # Actual mean minus its possible value under the opposite sign.
    # Both real channels enter. Reuse a shared reading once per corner.
    a = 0.4 * w * (1 - np.exp(-1j * w / 9))
    b = -0.6 * w * (1 - np.exp(1j * w / 6))
    coef = np.column_stack((a.imag, a.real, b.imag, b.real))
    return dict(
        count=len(t),
        mask=sha256(mask.tobytes()).hexdigest(),
        same=wager(1),
        next=wager(2),
        norm=denom,
        response=float(np.sum(coef * raw[t + 2, v]) / denom),
        se=float(np.sqrt(3 * np.sum(coef**2)) / denom),
    )


def run(*roots):
    out = dict(
        plan=sha256((HERE / "MISSED_PLAN.md").read_bytes()).hexdigest(),
        threshold=800,
        cutoff=CUTOFF,
        histories={},
    )
    for root, (key, pin) in zip(roots, surveys.ARCHIVES, strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        assert digest == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        n, u, mask = mask_and_weight(info, tape)
        out["histories"][key.split("-")[1].split("/")[0]] = dict(
            manifest=digest,
            writes=info["passes"],
            terminal=n,
            exposed=int(np.count_nonzero(u)),
            **score(tape["rate"], u, mask),
        )
        del tape, info
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
