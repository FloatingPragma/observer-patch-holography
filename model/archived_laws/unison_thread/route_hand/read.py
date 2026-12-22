"""Signed comparisons at first actual release, not at an inserted detector."""

import json
from pathlib import Path
import sys

import numpy as np
from . import collect, forecast
from ...chime import sphere


def backwards(info, lab, answers, row):
    """From the first reported sign invert the slot permutations to the origin."""
    w = sphere._codes(info).reshape(len(lab[0]), -1, 3)
    j = row["j"]
    length = row["t"]
    if not abs(answers[length - 1, j]) == 1:
        raise ValueError("absent sign")
    events = []
    for k in reversed(range(length)):
        if j != row["closes"][k + 1] or (k + 1 != length and answers[k, j]):
            raise ValueError("marker was read earlier")
        pos = 2
        while pos >= 0:
            word = int(w[j, k, pos])
            other = int(lab[k, j, pos])
            op = int(np.flatnonzero(lab[k, other] == j).item())
            # Read leaving loads first. A swap returns the lineage to the peer.
            x, y = divmod(word % 9, 3)
            if (x + y) % 2 and x != word // 27:
                j, other = other, j
                pos, op = op, pos
            events.append(
                [k + 1, j, other, pos, op, int(w[j, k, pos]), int(w[other, k, op])]
            )
            pos -= 1
    if j != row["origin"] or events[::-1] != [[e[0], *e[2:]] for e in row["events"]]:
        raise ValueError("wrong lineage")
    return int(answers[length - 1, row["j"]])


def run(job):
    base, key, data = job
    info, tape, signs, seal = collect.source(base, key, data)
    special = key.startswith(collect.ANCHOR)
    kept, focus, released = collect.rows(info, tape["lab"], special)
    scored = key == collect.ANCHOR or not special
    tracks = kept.copy() if scored else []
    if special:
        target = collect.clip(focus)
        target["focus"] = True
        tracks.append(target)
    estimates = forecast.calculate(info, tape, tracks)
    results = []
    fork = None
    vectors = None
    if special:
        value = backwards(info, tape["lab"], signs, focus)
        _, err, v, w = estimates.pop()
        if signs[54, 397] != 0 or max(err, float(max(abs(v - w)))) > forecast.PAD:
            raise ValueError("missing agreement at reunion")
        fork = dict(
            origin=focus["origin"],
            read=[focus["t"], focus["j"], value],
            like=focus["same"],
            cancel=focus["cancel"],
            count=len(focus["moves"]),
            track=[e for e in focus["events"] if e[0] in (54, 55)],
            vector_error=float(max(abs(v - w))),
        )
        vectors = v, w
    if scored:
        for row, (p, error, _, _) in zip(kept, estimates, strict=True):
            ans = backwards(info, tape["lab"], signs, row)
            a, b = row["cut"]
            start, stop = forecast.interval(row)
            results.append(
                [
                    row["origin"],
                    row["q"],
                    int(row["ambiguous"]),
                    row["t"],
                    row["j"],
                    ans,
                    start,
                    stop,
                    b + 1 - a,
                    *[round(p[k], 12) for k in forecast.NAMES],
                    float(error),
                    [x[2] for x in row["moves"][a : b + 1]],
                ]
            )
    out = dict(seal=seal, releases=released, rows=results)
    if fork:
        out["fork"] = fork
    return key, out, vectors


def compare(vectors):
    baseline = vectors[collect.ANCHOR + "-meter"]
    distances = {}
    for key, pair in vectors.items():
        if pair is None:
            continue
        values = []
        for a, b in zip(baseline, pair, strict=True):
            a = a / np.linalg.norm(a)
            b = b / np.linalg.norm(b)
            # Trace distance and a hypothetical odd-site analyser at 397.
            z = np.vdot(a, b)
            d = np.linalg.norm(b - z * a)

            def measure(v):
                return abs(v[0] - 1j * v[3]) ** 2 / 2

            values.append([float(d), float(measure(a)), float(measure(b))])
        if max(abs(u - v) for u, v in zip(*values, strict=True)) > forecast.PAD:
            raise ValueError("unreliable overlap")
        distances[key] = values[0]
    return distances


def report(root):
    meta = {k: collect.archive.digest(p) for k, p in collect.ROOTS.items()}
    rows = {}
    vectors = {}
    for job in collect.cases(root):
        k, d, v = run(job)
        rows[k] = d
        vectors[k] = v
        print(k, len(d["rows"]), flush=True, file=sys.stderr)
    return dict(
        plan=collect.archive.digest(collect.HERE / "PLAN.md"),
        manifests=meta,
        comparison=compare(vectors),
        runs=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), separators=(",", ":")))
