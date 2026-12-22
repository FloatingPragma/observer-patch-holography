"""One frozen numerator, diagnostics and the phase cover at 99 percent."""

from itertools import product
import json
import numpy as np
from . import read, region as g

FILE = read.HERE / "receipts.json"


def load():
    payload = json.loads(FILE.read_bytes())
    if payload["plan"] != read.collect.archive.digest(read.PLAN) or payload[
        "archive"
    ] != read.collect.archive.digest(read.MANIFEST):
        raise ValueError("unexpected inputs")
    if (
        payload["seal"]["receiver"] != 397
        or payload["seal"]["active_sha256"]
        != json.loads(read.MANIFEST.read_bytes())["cases"][read.collect.ANCHOR][
            "seals"
        ][0]["active_sha256"]
    ):
        raise ValueError("unexpected receiver")
    x = np.asarray(payload["measurements"])
    if x.shape != (512, 11) or not np.isfinite(x).all():
        raise ValueError("wrong records")
    if not (
        np.all(abs(x[:, 3]) == 1)
        and np.all(x[:, :3] == x[:, :3].astype(int))
        and np.all((x[:, 1:3] >= 0) & (x[:, 1:3] < 1280))
        and len(set(x[:, 2])) == len(x)
        and len(set(map(tuple, x[:, :2]))) == len(x)
        and np.all((x[:, 0] >= read.TURN) & (x[:, 0] <= read.END))
    ):
        raise ValueError("reused or missing outcomes")
    c = x[:, 4:10:2] + 1j * x[:, 5:10:2]
    if not (
        np.all((x[:, -1] >= 0) & (x[:, -1] <= read.PAD)) and np.all(abs(c).sum(1) <= 1)
    ):
        raise ValueError("unresolved probability")
    return x, c


def summary(c, s):
    p = g.probabilities(c, g.NOMINAL)
    q = g.probabilities(c, [0, 0])
    u = np.stack([p, 1 - p])
    v = np.stack([q, 1 - q])
    if min(u.min(), v.min()) <= g.PAD:
        raise ValueError("unresolved stop")
    obs = g.lower(c, s) - np.log(g.prob_sign(q, s) + g.PAD).sum() - g.SAFETY
    kl = (u * np.log(u / v)).sum()
    var = (p * (1 - p) * np.log(p * (1 - q) / (q * (1 - p))) ** 2).sum()
    miss = np.sqrt(100) * np.prod(
        ((u + g.PAD) * np.sqrt((v + g.PAD) / (u - g.PAD))).sum(0)
    )
    return dict(
        n=len(c),
        log_ratio=float(np.log(g.prob_sign(p, s) / g.prob_sign(q, s)).sum()),
        positive=int(sum(s > 0)),
        expected=float(p.sum()),
        stop_expected=float(q.sum()),
        log_lower=float(obs),
        nominal_mean=float(kl),
        nominal_sd=float(np.sqrt(var)),
        miss_bound=min(1.0, float(miss * np.exp(g.SAFETY))),
    )


def report():
    x, c = load()
    s = x[:, 3]
    keep, counts = g.cells(c, s)
    early = {}
    for t in (55, 56, 58, 60, 65, 70):
        idx = x[:, 0] <= t
        early[str(t)] = summary(c[idx], s[idx])
    local = x[:, 1] == 397
    p = g.probabilities(c[local], g.NOMINAL)
    q = g.probabilities(c[local], [0, 0])
    success = 0.5 * sum(
        max(np.prod(g.prob_sign(p, np.array(z))), np.prod(g.prob_sign(q, np.array(z))))
        for z in product([1, -1], repeat=len(p))
    )
    return dict(
        sha256=read.collect.archive.digest(FILE),
        max_error=float(x[:, -1].max()),
        phases=g.NOMINAL.tolist(),
        main=summary(c, s),
        at_397=dict(**summary(c[local], s[local]), optimal_success=float(success)),
        through=early,
        grid=g.N,
        counts=counts,
        triplet=g.cover(keep[:, 0]),
        doublet=g.cover(keep[:, 1]),
        duration=g.duration(keep),
        strips=g.strips(keep),
    )


if __name__ == "__main__":
    print(json.dumps(report(), separators=(",", ":")))
