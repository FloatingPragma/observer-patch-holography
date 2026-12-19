"""Can a last random offer affect other edges before survey delivery?"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

from . import surveys
from ..cycles import paths, prices

HERE = Path(__file__).parent
PIN = "43ca9a6244a8fd3d4cb763b469552760f6b80d7591222a26f2182a62a18d8694"
RATES = np.r_[1.0, -1.0].reshape(2, 1) * 2.0 ** (-np.arange(1, 10))
NAMES = ("717002", "818010", "919006", "1020040")


def plan():
    marker = b"<!-- End of fixed comparison -->\n"
    fixed = (HERE / "ELECTRIC.md").read_bytes().split(marker)[0] + marker
    if sha256(fixed).hexdigest() != PIN:
        raise ValueError("changed electric plan")
    return PIN


def assess(ticks, signs, responses, writes, horizon, links):
    """One product per nonoverlapping residue, then an equal-weight mixture."""
    if horizon not in (0, 1, 4, 8):
        raise ValueError("unexpected horizon")
    stride = 1 if horizon <= 1 else horizon + 1
    full = ticks + horizon + 1 < writes
    r, x = ticks[full], responses[full]
    S = np.bincount(r, weights=signs[full] * x, minlength=writes)
    V = np.bincount(r, weights=x * x, minlength=writes)
    lam = RATES.ravel()[None, :]
    logs = S[:, None] * lam - V[:, None] * lam**2 / 2
    if horizon:
        logs = np.logaddexp(np.log(1 / 16), np.log(15 / 16) + logs)
        logs[np.unique(ticks[~full])] = np.log(1 / 16)
    elif not full.all():
        raise ValueError("an odd last contact must guarantee survival")
    mixtures = np.stack([logs[1 + a :: stride].sum(0) for a in range(stride)])
    return dict(
        eligible=int(len(ticks)),
        complete=int(full.sum()),
        tested=int(np.sum(full & (links > 0))),
        target_uses=int(links[full].sum()),
        signed_sum=float(S.sum()),
        squares=float(V.sum()),
        log_e=float(logsumexp(mixtures) - np.log(mixtures.size)),
    )


def targets(pair, kick, ticks, sources, remote):
    """One list of target indices and orientations for each source."""
    C = kick.tocsc()
    neighbors = np.diff(C.indptr)
    ring = (kick.indices.reshape(-1, 2))[sources]
    sense = np.sign(kick.data.reshape(-1, 2))[sources]
    n = len(sources)
    j = np.arange(6)
    size = neighbors[ring]
    start = C.indptr[ring]
    width = j < size[..., None]
    ids = start[..., None] + np.where(width, j, 0)
    edge = C.indices[ids]
    weight = -sense[..., None] * C.data[ids] * 3
    at_home = np.zeros((ticks.max(initial=0) + 1, pair.max() + 1), bool)
    at_home[ticks[:, None], pair[sources]] = True
    width &= ~at_home[ticks[:, None, None, None], pair[edge]].any(axis=3)
    if remote:
        edge = (edge + len(pair) // 2) % len(pair)
        seen = np.zeros((len(at_home), kick.shape[1]), bool)
        seen[ticks[:, None], ring] = True
        corners = kick.indices.reshape(-1, 2)[edge]
        width &= ~seen[ticks[:, None, None, None], corners].any(axis=3)
        width &= ~at_home[ticks[:, None, None, None], pair[edge]].any(axis=3)
    return edge.reshape(n, 12), (weight * width).reshape(n, 12)


def score(info, tape):
    if "seed" in info:
        raise ValueError("sealed observations required")
    mesh, left, right, u, v, new = paths.arrangements(info, tape["lab"])
    f = new - u
    eligible = (left == 2) & (right == 2) & ((u + v) % 2 == 1)
    eligible[0] = False
    t, e = np.nonzero(eligible)
    if np.any(t == len(f) - 1):
        raise ValueError("terminal odd comparison")
    sign = np.sign(tape["lo"][t, e] - tape["hi"][t, e])
    np.testing.assert_array_equal(sign, (2 * new - u - v)[t, e])
    kick = prices.kick_matrix(mesh)
    y = (tape["lo"] + tape["hi"]) / 2
    flux = np.diff(y, axis=0) - f[:-1]
    direct = (y[t + 1, e] - y[t, e]) / 2.45
    results = dict(direct=assess(t, sign, direct, len(y), 0, np.ones_like(t)))
    for remote in (False, True):
        edges, coeff = targets(mesh.pair, kick, t, e, remote)
        count = np.count_nonzero(coeff, axis=1)
        total = np.zeros_like(coeff)
        for h in range(2 if remote else 9):
            complete = t + h + 1 < len(y)
            if h == 0:
                change = flux[t[:, None], edges]
            else:
                total[complete] += flux[t[complete, None] + h, edges[complete]]
                change = total
            if h not in (0, 1, 4, 8) or (remote and h == 0):
                continue
            val = np.sum(coeff * change, axis=1) / 6
            name = (
                "remote" if remote else {0: "same", 1: "next", 4: "four", 8: "eight"}[h]
            )
            results[name] = assess(t, sign, val, len(y), h, count)
    return results


def run(*roots):
    data = dict(plan=plan(), threshold=2400)
    for k, root in zip(NAMES, roots, strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        if digest != surveys.records.booking.digest(root / "manifest.json"):
            raise ValueError("wrong archive")
        if not (root / f"shuttle/L3-{k}/quiet/home.json").exists():
            raise ValueError("wrong order")
        data[k] = dict(manifest=digest, writes=info["passes"], tests=score(info, tape))
    return data


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
