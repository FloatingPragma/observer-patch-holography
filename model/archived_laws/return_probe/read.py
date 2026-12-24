"""Read the three additions from each addressed home. Ignore vote traces and simulator inputs."""

from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from math import fsum, log, sqrt
from pathlib import Path

import numpy as np

from ..return_vote import law, run
from ..return_vote.frames import R, opposite, ports
from .hardware import layout
from .panel import ARMS, SEEDS, NEXT, TRANSVERSE


def cosine(i, j):
    if i == j:
        return 1.0
    if opposite[i] == j:
        return -1.0
    return (1 if j in R[i] else -1) / sqrt(5)


def forecast(u, v, axis=0, rotate=True):
    """Only the scorer knows the input labels."""
    x, y, z = cosine(u, axis), cosine(v, axis), cosine(u, v)
    last = 1 + z - 2 * x * y if rotate else 1 - z
    raw = np.array([(1 + x) * (1 + y), (1 - x) * (1 - y), last])
    if np.min(raw) < 0:
        raise ValueError("invalid forecast")
    return raw / raw.sum()


def recover(doc, plans, words):
    symbols = doc["slots"]
    results = {}
    for corner, (home, u, target, v) in plans.items():
        additions = []
        for _, changes in doc["journal"][str(home)]:
            row = {}
            for key, index in changes:
                if key[0] != corner:
                    continue
                x, y = symbols[index]
                if x != y or tuple(key) in row:
                    raise ValueError("invalid paired record")
                row[tuple(key)] = words[tuple(map(tuple, x))]
            if row:
                additions.append(row)
        first, second, last = additions
        if (
            len(first) != 2
            or first.keys() & second.keys()
            or set(second) != {u, v}
            or set(last) != {target}
        ):
            raise ValueError("wrong order or missing contacts")
        results[corner] = (first, second, last[target])
    return results


def direction(word):
    q, s = word
    return q if s > 0 else opposite[q]


def transverse(u, v, *, rotate):
    a, b, c = cosine(u, 0), cosine(v, 0), cosine(u, v)
    m = cosine(1, 0)
    xx = (cosine(u, 1) - a * m) * (cosine(v, 1) - b * m) / (1 - m * m)
    shift = (3 * (a + b) + (1 if rotate else -1) * 4 * (2 * xx + a * b - c)) / 5
    raw = np.array([1 + a * b + shift, 1 + a * b - shift, 1 + c - 2 * a * b])
    if raw.min() < -1e-14:
        raise ValueError("invalid probability")
    raw[abs(raw) < 1e-14] = 0
    return raw / (3 + c)


def compare(table, expected, rival, model=forecast):
    gain = []
    impossible = 0
    for u, v in np.ndindex(12, 12):
        p, q = model(u, v, rotate=expected), model(u, v, rotate=rival)
        for k, n in enumerate(table[u, v]):
            if n == 0:
                continue
            if p[k] <= 0:
                raise ValueError("an event excluded by the detector")
            if q[k] <= 0:
                impossible += int(n)
            else:
                gain.append(n * log(p[k] / q[k]))
    return dict(
        rival_zeros=impossible,
        finite_log_terms=fsum(gain),
        threshold_met=bool(impossible or fsum(gain) >= log(1000)),
        outcomes=table.sum(axis=(0, 1)).tolist(),
        parallel=table[0, 0].tolist(),
        opposite=table[0, opposite[0]].tolist(),
    )


def preparations(root, seeds, arms):
    raw = (root / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    if set(manifest) != {str(seed) for seed in seeds}:
        raise ValueError("incomplete seed list")
    _, desk = law.issue(next(run.screens()))
    plans = layout(desk)
    words = run.calibration()
    for seed in seeds:
        rows = []
        for arm in arms:
            payload = gzip.decompress((root / arm / f"{seed}.json.gz").read_bytes())
            if sha256(payload).hexdigest() != manifest[str(seed)][arm]:
                raise ValueError("delivery mismatch")
            readings = recover(json.loads(payload), plans, words)
            if arm == "ordinary":
                ordinary = readings
            for corner, (first, second, answer) in readings.items():
                if ordinary[corner][:2] != (first, second):
                    raise ValueError("changed preparation")
                _, left, _, right = plans[corner]
                u, v = direction(second[left]), direction(second[right])
                rows.append((arm, corner, u, v, answer))
        yield rows


def measure(root, biased=False):
    arms, seeds, model = (
        (TRANSVERSE, NEXT, transverse) if biased else (ARMS, SEEDS, forecast)
    )
    raw = (root / "manifest.json").read_bytes()
    ledger = {
        arm: np.zeros((12, 12, 12 if arm == "ordinary" else 3), dtype=int)
        for arm in arms
    }
    codes = {(0, 1): 0, (0, -1): 1, (1, 1): 2}
    for rows in preparations(root, seeds, arms):
        for arm, _, u, v, answer in rows:
            k = direction(answer) if arm == "ordinary" else codes[answer]
            ledger[arm][u, v, k] += 1
    counts = ledger["ordinary"].sum(axis=2)
    if counts.sum() != len(seeds) * 12:
        raise ValueError("missing trial")
    for arm in arms[1:]:
        if not np.array_equal(ledger[arm].sum(axis=2), counts):
            raise ValueError("different panel")
    t = np.array([cosine(i, 0) for i in ports])
    prefer_equal = (1 + t) ** 2 / 16 > (1 - t * t) / 8
    first = ledger["ordinary"][0, 0]
    second = ledger["ordinary"][0, opposite[0]]
    out = dict(
        manifest=sha256(raw).hexdigest(),
        seeds=len(seeds),
        trials=int(counts.sum()),
        missing=np.argwhere(counts == 0).tolist(),
        count_range=[int(counts.min()), int(counts.max())],
        ordinary=dict(
            parallel=first.tolist(),
            opposite=second.tolist(),
            errors=[int(first[~prefer_equal].sum()), int(second[prefer_equal].sum())],
        ),
    )
    out[arms[1]] = compare(ledger[arms[1]], True, False, model)
    out[arms[2]] = compare(ledger[arms[2]], False, True, model)
    return out, ledger


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--biased", action="store_true")
    opt = cli.parse_args()
    result, _ = measure(opt.root, opt.biased)
    print(json.dumps(result, indent=2, allow_nan=False))
