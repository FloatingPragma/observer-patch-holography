"""First-encounter work and strict-pair predictions on delivered Latch journals."""

from collections import defaultdict
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import native, sky_flux as sky, sky_source

OUT = Path(__file__).with_suffix(".json")
PHASE = {"pi": -1, "zero": 1, "positive_quarter": 1j, "negative_quarter": -1j}


def ray_readings(info, tape):
    """Recover the outgoing squared radius using the close and the entrance loops."""
    mesh = sky.current.layout(info)
    w = sky.read.words(info)[0]
    lo, hi = tape["lo"][0], tape["hi"][0]
    a, d = (lo + hi) / 2, (lo - hi) / 2
    r2 = a * a + d * d
    if (a == 0).any() or (d == 0).any():
        raise ValueError("unresolved entrance ray")
    theta = d * np.sqrt((1 + 1 / r2) / 3)
    links = sky.current.reader.pulses(native.ports.H[mesh.port], theta)
    _, grad = sky.current.reader.loops_and_gradient(mesh, links)
    f = sky.front._gains(mesh, w[None], tape["lab"][:1])[0]
    # Resolve the ray by its known direction. No formula for the outgoing radius here.
    residual = tape["close"][0] + sky.current.central(grad) / 3 - f
    loss = 1 + r2 - (residual / a) ** 2 * r2
    return mesh, w, f, loss


def first_meetings(mesh, w, f, loss, tape):
    """Eligibility uses the recorded order, not the results of the split."""
    lo, hi = mesh.pair.T
    visits = tape["lab"][0]
    chosen = np.flatnonzero((visits[lo, 0] == hi) & (visits[hi, 0] == lo))
    start = w[:, 0] // 27
    rows = []
    for e in chosen:
        a, b = mesh.pair[e]
        outside = np.delete(start, [a, b])
        if not (0 in outside and 2 in outside):
            raise ValueError("start of service can depend on the tested pair")
        code = int(w[a, 0])
        if code // 9 % 3 != start[b] or code // 3 % 3 - start[a] != f[e]:
            raise ValueError("bad load report")
        rows.append(
            dict(
                edge=int(e),
                homes=[int(a), int(b)],
                word=code,
                gain=int(f[e]),
                ray_loss=float(loss[e]),
            )
        )
    return rows


def columns(mesh, path):
    hand = native.free(1)
    for side, (edge, lo, hi, moved, _) in path:
        a, d = (lo + hi) / 2, (lo - hi) / 2
        angle = d * sqrt((1 + 1 / (a * a + d * d)) / 3)
        port = int(mesh.port[edge])
        if moved:
            hand = native.ports.pulse(port, side * d / sqrt(3)) @ hand
        hand = native.ports.pulse(port, side * angle) @ hand
    return hand


def probabilities(left, right, sites, phase):
    wave = left @ np.array([[1, 1], [1, phase]]) @ right.T / 2
    out = np.array(
        [
            np.linalg.norm(p @ wave @ q.T) ** 2
            for p in native.projectors(sites[0])
            for q in native.projectors(sites[1])
        ]
    )
    if (out <= 0).any() or abs(out.sum() - 1) > 1e-10:
        raise ValueError("nonpositive or unnormalized probability")
    return out


def dephase(left, right, sites, axis):
    """Discard interference between the two block rows or columns of the pair."""
    wave = np.array([[1, 1], [1, -1]]) / 2
    parts = []
    for i in range(2):
        piece = wave.copy()
        if axis == 0:
            piece[i, :] = 0
        else:
            piece[:, i] = 0
        parts.append(left @ piece @ right.T)
    return [
        sum(np.linalg.norm(p @ part @ q.T) ** 2 for part in parts)
        for p in native.projectors(sites[0])
        for q in native.projectors(sites[1])
    ]


def predictions(mesh, w, tape):
    paths = sky_source.routes(mesh, tape, w)
    linked = defaultdict(list)
    for site, path in enumerate(paths):
        strict = [token[0] for _, token in path if token[-1]]
        if len(strict) > 1:
            raise ValueError("hand paired twice")
        if strict:
            linked[strict[0]].append(site)
    if 2 * len(linked) != np.isin(w, [22, 58]).sum():
        raise ValueError("strict pair count")
    forecast = []
    for edge, sites in sorted(linked.items()):
        if len(sites) != 2:
            raise ValueError("incomplete strict pair")
        left, right = (columns(mesh, paths[j]) for j in sites)
        probs = {
            name: probabilities(left, right, sites, phase).tolist()
            for name, phase in PHASE.items()
        }
        # Randomize the joint doublet sign independently on each strict pair.
        probs["random_sign"] = ((np.array(probs["pi"]) + probs["zero"]) / 2).tolist()
        joint = np.array(probs["pi"]).reshape(2, 2)
        probs["independent"] = (
            np.outer(joint.sum(axis=1), joint.sum(axis=0)).ravel().tolist()
        )
        probs["dephase_left"] = dephase(left, right, sites, 0)
        probs["dephase_right"] = dephase(left, right, sites, 1)
        forecast.append(dict(edge=edge, sites=sites, probabilities=probs))
    return forecast


def score(groups):
    total = defaultdict(float)
    for row in groups:
        a, b = row["signs"]
        outcome = (2 if a < 0 else 0) + (1 if b < 0 else 0)
        for k, p in row["probabilities"].items():
            total[k] += log(p[outcome])
    return {k: total["pi"] - total[k] for k in total if k != "pi"}


def information(groups):
    values = []
    for row in groups:
        p = np.array(row["probabilities"]["pi"])
        q = np.array(row["probabilities"]["independent"])
        values.append(float(p @ np.log(p / q)))
    return dict(mean=float(np.mean(values)), maximum=max(values))


def audit(info, tape, hand):
    mesh, w, f, loss = ray_readings(info, tape)
    mutual = first_meetings(mesh, w, f, loss, tape)
    pairs = predictions(mesh, w, tape)
    for row in pairs:
        for j in row["sites"]:
            np.testing.assert_array_equal(tape["view"][0, j], native.analyser(j))
        signs = hand[0, row["sites"]]
        if not np.isin(signs, [-1, 1]).all():
            raise ValueError("missing recorded sign")
        row["signs"] = signs.tolist()
    return dict(
        contacts=len(f),
        mutual=mutual,
        strict=pairs,
        advantage=score(pairs),
        maximum_error=float(np.max(abs(loss - f * f))),
    )


def report():
    cases = {}
    for trials in (sky.held.load(), sky.fresh.load(), sky.holdout.trials()):
        for arm, (info, t, h) in trials:
            if (len(arm) == 3 and arm[1:] == (-1, 0)) or arm[1:] == (0, -1, 0):
                cases[str(arm[0])] = audit(info, t, h)
    if len(cases) != 14:
        raise ValueError("ordinary starts")
    groups = [pair for v in cases.values() for pair in v["strict"]]
    mutual = [row for v in cases.values() for row in v["mutual"]]
    first = [
        row
        for v in cases.values()
        for row in v["strict"]
        if row["edge"] in {e["edge"] for e in v["mutual"]}
    ]
    return dict(
        contacts=sum(r["contacts"] for r in cases.values()),
        mutual=len(mutual),
        strict=len(groups),
        advantage=score(groups),
        sign_information=information(groups),
        mutual_strict=len(first),
        mutual_advantage=score(first),
        mutual_sign_information=information(first),
        maximum_error=max(r["maximum_error"] for r in cases.values()),
        cases=cases,
    )


if __name__ == "__main__":
    data = report()
    print({k: v for k, v in data.items() if k != "cases"})
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
