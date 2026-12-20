"""Evaluate the two hand comparisons against the sealed observer measurements."""

from hashlib import sha256
import json
from math import log
from pathlib import Path
import sys

import numpy as np

from . import layers, walk

HERE = Path(__file__).parent
BASE = HERE.parent / "seat_clock" / "view"
PACKETS = {
    "1963001": ("e2569319848a2a5360a954d8801f193d3687086b4958b526cdb3ebf268616bec", 65),
    "1973001": ("d2d58b71f02cbaa3dbaeb488024b9cf0bb6eeb138fb1610b3f04a4480e59e998", 63),
}
LIMIT = log(800)
EPS = 1e-7


def compare(head, tape):
    first = layers.forecast(head, tape)
    other = walk.forecast(head, tape)
    if first.keys() != other.keys():
        raise ValueError("detector mismatch")
    max_error = 0.0
    for key, r in first.items():
        if any(r[k] != other[key][k] for k in ("origin", "other", "moves", "like")):
            raise ValueError("different identity or exposure")
        p = np.array(r["p"])
        if not np.all((p >= 0) & (p <= 1)):
            raise ValueError("invalid probability")
        check = np.abs(p - other[key]["p"])
        if not np.all(check <= EPS):
            raise ValueError("disagreement beyond tolerance")
        max_error = max(max_error, float(check.max()))
        if abs(p[0] - p[3]) > 1e-10:
            raise ValueError("scalar split changed the sign probability")
        if not r["like"] and (abs(p[0] - p[1]) > 1e-10 or r["origin"] != r["other"]):
            raise ValueError("ordinary route changed on the blank")
    return first, max_error


def score(rows, index, sign):
    keys = sorted(rows)
    outcomes = np.array([sign[t - 1, j] for t, j in keys])
    if not (abs(outcomes) == 1).all():
        raise ValueError("missing observed sign")
    full, control = np.array([[rows[k]["p"][i] for k in keys] for i in (0, index)])
    if not np.all((control > 0) & (control < 1) & (full > 0) & (full < 1)):
        raise ValueError("deterministic outcome needs a separate score")
    p = np.where(outcomes == 1, full, 1 - full)
    q = np.where(outcomes == 1, control, 1 - control)

    def advantage(a, b):
        if np.any(a <= EPS):
            return None
        return float(np.log((a - EPS) / (b + EPS)).sum())

    alpha = advantage(p, q)
    beta = advantage(q, p)
    expected = full * np.log(full / control) + (1 - full) * np.log(
        (1 - full) / (1 - control)
    )
    return dict(
        signs=len(keys),
        plus=int(sum(outcomes == 1)),
        expected_plus=float(full.sum()),
        control_plus=float(control.sum()),
        exposure=float(expected.sum()),
        full_over_control=alpha,
        control_over_full=beta,
        with_opportunity=sum(bool(r["opportunities"]) for r in rows.values()),
        changed_origin=sum(
            index == 1 and r["origin"] != r["other"] for r in rows.values()
        ),
        unchanged_probability=int((abs(full - control) <= 1e-10).sum()),
    )


def packet(root, key):
    path = root / f"L3-{key}.npz"
    digest, labels = PACKETS[key]
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("different clock reports")
    with np.load(path, allow_pickle=False) as z:
        head = json.loads(z["head"].item())
        if head["passes"] != labels or "seed" in head:
            raise ValueError("wrong history")
        return head, {k: z[k] for k in ("lo", "hi", "lab")}, z["sign"]


def summarize(head, sign, rows, delta):
    like = {k: r for k, r in rows.items() if r["like"]}
    moving = {k: r for k, r in rows.items() if r["moves"] >= 2}
    clear = {k: r for k, r in moving.items() if not r["like"]}
    initial = sum(x != 1 for x in head["initial_loads"])
    t, j = min(k for k, r in like.items() if r["origin"] != r["other"])
    row = like[t, j]
    return dict(
        labels=head["passes"],
        released=len(rows),
        censored=initial - len(rows),
        opportunities_on_released=sum(r["opportunities"] for r in rows.values()),
        released_with_opportunity=sum(bool(r["opportunities"]) for r in rows.values()),
        maximum_error=delta,
        first_rerouted=dict(
            label=t,
            detector=j,
            origin=row["origin"],
            other=row["other"],
            q=row["q"],
            observed=int(sign[t - 1, j]),
            ordinary_plus=row["p"][0],
            exchange_plus=row["p"][1],
        ),
        exchange=score(like, 1, sign),
        split=score(moving, 2, sign),
        split_without_like=score(clear, 2, sign),
    )


def one(head, tape, sign):
    return summarize(head, sign, *compare(head, tape))


def report(root=BASE):
    return dict(
        plan=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        limit=LIMIT,
        cases={k: one(*packet(root, k)) for k in PACKETS},
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else BASE),
            indent=2,
            allow_nan=False,
        )
    )
