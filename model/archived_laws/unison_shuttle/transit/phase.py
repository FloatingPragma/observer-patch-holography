"""Randomized loop-turn tests using one receiver's signed comparison words."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp

from ..cycles import paths, prices
from . import surveys

HERE = Path(__file__).parent
NAMES = ("717002", "818010", "919006", "1020040")
EXPECTED = "04ff982bea3c1de10fe73adb755701a2c9f3c35d7d1f1f6372ced717a2e420b9"
LIMIT = 32 / 0.01
LEVEL = np.r_[1.0, -1.0][:, None] * 2.0 ** (-np.arange(2, 9))


def plan():
    marker = b"<!-- End of fixed comparison -->\n"
    fixed = (HERE / "PHASE.md").read_bytes().split(marker)[0] + marker
    if sha256(fixed).hexdigest() != EXPECTED:
        raise ValueError("changed phase comparison")
    return EXPECTED


def registered(info, tape):
    if "seed" in info:
        raise ValueError("expected a delivered survey")
    mesh, left, right, lo, hi, new = paths.arrangements(info, tape["lab"])
    kick = prices.kick_matrix(mesh)
    ring = kick.multiply(np.bincount(kick.indices) / 2).tocsr()
    ring.data = np.rint(ring.data)
    assert np.all(abs(ring.data) == 1)
    assert np.all(np.diff(ring.indptr) == 2)
    sign = np.sign(tape["lo"] - tape["hi"]).astype(np.int8)
    assert np.all(abs(sign) == 1)
    odd = (lo + hi) % 2 == 1
    np.testing.assert_array_equal(2 * new - lo - hi, sign * odd)
    last = (left == 2) & (right == 2) & odd
    return ring, (new - lo).astype(np.int8), sign * last, sign * odd


def prior(closes, f):
    """Circulations through each label, after advancing earlier closes."""
    total = np.cumsum(f, axis=0)
    history = closes - total
    out = history.copy()
    for j in range(1, 4):
        out[j:] += history[:-j]
    return total + out / np.minimum(4, np.arange(1, len(out) + 1))[:, None]


def factor(s, v, secondary):
    # Inputs index t=2,...,T-1. A write containing no wagers contributes zero log.
    rate = LEVEL.reshape(1, -1)
    logs = s[:, None] * rate - 0.5 * v[:, None] * rate**2
    if secondary:
        logs = np.logaddexp(np.log(1 / 16), logs + np.log(15 / 16))
    return np.stack((logs[:63].sum(0), logs.sum(0)))


def assess(ticks, weights, signs, secondary, count):
    rows, logs = [], []
    for w in weights:
        s = np.bincount(ticks, weights=signs * w, minlength=count)
        v = np.bincount(ticks, weights=w**2, minlength=count)
        logs.append(factor(s, v, secondary))
        rows.append(
            [dict(s=float(s[:n].sum()), v=float(v[:n].sum())) for n in (63, len(s))]
        )
    value = logsumexp(logs) - np.log(np.size(logs))
    if secondary:
        value -= np.log(16)
    return dict(log_e=value, scores=rows)


def rotate(x, circulation):
    return x * np.exp(1j * circulation[..., None] * np.array([1 / 9, -1 / 6]))


def score(ring, signed, tested, reference, secondary=False, remote=False):
    t, edge = np.nonzero(signed)
    corners = ring.indices.reshape(-1, 2)[edge]
    senses = ring.data.reshape(-1, 2)[edge]
    if remote:
        target = (corners + ring.shape[1] // 2) % ring.shape[1]
        mask = np.ones((len(signed), ring.shape[1]), bool)
        mask[t[:, None], corners] = False
        senses *= mask[t[:, None], target]
        corners = target
    values = tested[t[:, None], corners]
    ref = reference[t[:, None], corners]

    def channel(x):
        return ((x.imag @ [0.4, -0.6]) * senses).sum(axis=1)

    weights = (channel(values) / 2, channel(values * ref.conj()) / 6)
    return assess(t, weights, signed[t, edge], secondary, len(signed))


def compare(info, tape):
    ring, f, selected, odd = registered(info, tape)
    current = (ring.T @ f.T).T
    close = (ring.T @ tape["close"].T).T
    raw = tape["rate"]
    x = raw[:, :, ::2] + 1j * raw[:, :, 1::2]
    ref = rotate(x[1:-1], prior(close[:-2], current[:-2]))
    sel = selected[1:-1]
    every = odd[1:-1]
    base = current[1:-1]
    coin = (ring.T @ sel.T).T / 2
    stats = dict(same=score(ring, sel, x[1:-1], x[:-2]))
    for tag, a in (("absent", 0), ("calibrated", 1), ("reversed", -1)):
        tested = rotate(x[2:], -(base + (a - 1) * coin))
        stats[tag] = score(ring, sel, tested, ref)
        if not a:
            stats["other"] = score(ring, sel, tested, ref, remote=True)
        other = rotate(x[2:], -a * base)
        stats["all_" + tag] = score(ring, every, other, ref, secondary=True)
    return dict(
        writes=len(raw),
        terminal=int(np.count_nonzero(sel)),
        labels=int(np.any(sel != 0, axis=1).sum()),
        odd=int(np.count_nonzero(every)),
        tests=stats,
    )


def run(*roots):
    out = dict(plan=plan(), threshold=LIMIT, histories={})
    for name, path in zip(NAMES, roots, strict=True):
        info, tape, digest = surveys.open_survey(path, 0)
        key, pin = surveys.ARCHIVES[NAMES.index(name)]
        if (
            name not in key
            or sha256((pin / "manifest.json").read_bytes()).hexdigest() != digest
        ):
            raise ValueError("wrong history")
        out["histories"][name] = dict(manifest=digest, **compare(info, tape))
        del info, tape
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
