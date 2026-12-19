"""Conditional hand signs on strict local firings with no transport."""

from hashlib import sha256
import json
from math import log
from pathlib import Path
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader
from ...unison_spindle import law
from ...unison_weave.law import PLUS, TEST
from ..transit import surveys
from .survey import SEEDS, HERE

ALTERNATIVES = ("frozen", "half", "slow", "fast", "uniform")


def stationary(info):
    code = sphere._codes(info).reshape(len(info["faces"]), info["passes"], 3)
    a, b, c = code // 27, code // 9 % 3, code // 3 % 3
    changed = a != c
    fired = changed.any(2).T
    swapped = (changed & ((a + b) % 2 == 1)).any(2).T
    selected = fired & ~swapped
    strict = np.abs(a.astype(np.int16) - b) == 2
    assert np.array_equal(strict, changed & ((a + b) % 2 == 0))
    first = np.zeros(fired.shape[1], dtype=int)
    windows = []
    for t, active in enumerate(fired):
        for i in np.flatnonzero(selected[t]).tolist():
            f = int(first[i])
            assert not fired[f:t, i].any() and strict[i, t].any()
            windows.append((i, f, t))
        first[active] = t + 1
    return fired, windows


def exposure(tape, slots, t):
    if not t:
        return 0.0
    y = (
        tape["lo"][max(0, t - 8) : t, slots] + tape["hi"][max(0, t - 8) : t, slots]
    ) / 2
    u = max(float(np.mean(y * y)) - 3, 0.0)
    return u / (3 + u)


def forecast(info, tape):
    fired, periods = stationary(info)
    layout = reader.layout(info)
    lookup = {tuple(pair): e for e, pair in enumerate(layout.pair.tolist())}
    slots = [np.flatnonzero((layout.pair == i).any(1)) for i in range(layout.n)]
    X = [
        [exposure(tape, slots[i], t) for t in range(f, last + 1)]
        for i, f, last in periods
    ]
    uniform = 1 - float(np.mean(np.concatenate(X))) / 2
    result = []
    for (i, f, last), weights in zip(periods, X, strict=True):
        hand = np.tile(PLUS[:, None], (1, 6))
        for t, x in enumerate(weights, f):
            rates = np.array([1, 0, 0.5, 1 - x / 2, 1 + x / 2, uniform])
            phases = np.exp(-1j * law.THETA * law.FREQUENCIES[:, None] * rates)
            hand = law.BASIS @ (phases * (law.BASIS.conj().T @ hand))
            for j in tape["lab"][t, i]:
                k = lookup[min(i, j), max(i, j)]
                phi = np.sqrt(reader.S) * (tape["lo"][t, k] - tape["hi"][t, k]) / 2
                v = np.expm1(1j * phi * (1 if i < j else -1))
                port = layout.port[k]
                hand = (
                    np.eye(5) + v * ports.P[port] + v.conjugate() * ports.Q[port]
                ) @ hand
        p = abs(TEST[i % 2].conj() @ hand) ** 2
        if not np.all((p > 0) & (p < 1)):
            raise ValueError("probability on boundary")
        result.append(
            dict(label=last + 1, first=f + 1, home=i, x=weights, p=p.tolist())
        )
    return result, fired, uniform


def score(rows):
    p = np.array([row["p"] for row in rows])
    plus = np.array([row["sign"] > 0 for row in rows])
    a = np.log(p[:, 0:1] / p[:, 1:])
    b = np.log((1 - p[:, 0:1]) / (1 - p[:, 1:]))
    prob = np.array([1.0])
    for v in p[:, 0]:
        prob = np.convolve(prob, [1 - v, v])
    n = int(plus.sum())
    tail = min(1.0, 2 * float(min(prob[: n + 1].sum(), prob[n:].sum())))
    return dict(
        plus=n,
        expected=float(p[:, 0].sum()),
        tail=tail,
        ratios=np.where(plus[:, None], a, b).sum(0).tolist(),
        kl=(p[:, 0:1] * a + (1 - p[:, 0:1]) * b).sum(0).tolist(),
    )


def history(root, base):
    info, tape, digest, hands = surveys.open_survey(root, 0, with_hands=True)
    assert digest == base["manifest"]
    rows, fired, uniform = forecast(info, tape)
    assert np.array_equal(fired.astype(int), abs(hands))
    visits = {
        (n, h) for e in base["excursions"] for n, h in enumerate(e["homes"], e["start"])
    }
    times = {t for t, i in visits}
    for row in rows:
        row["sign"] = int(hands[row["label"] - 1, row["home"]])
    return dict(
        manifest=digest,
        readings=rows,
        uniform=uniform,
        **score(rows),
        total_firings=int(fired.sum()),
        home0=sum(r["home"] == 0 for r in rows),
        during=sum(r["label"] in times for r in rows),
        on_route=sum((r["label"], r["home"]) in visits for r in rows),
    )


def run(roots):
    raw = (HERE / "survey.json").read_bytes()
    base = json.loads(raw)["histories"]
    d = {}
    for key, path in zip(SEEDS, roots, strict=True):
        d[key] = history(path, base[key])
        print(key, len(d[key]["readings"]), file=sys.stderr, flush=True)
    return dict(
        plan=sha256((HERE / "HAND_PLAN.md").read_bytes()).hexdigest(),
        survey=sha256(raw).hexdigest(),
        threshold=log(25 / 0.01),
        alternatives=ALTERNATIVES,
        histories=d,
    )


if __name__ == "__main__":
    print(json.dumps(run(list(map(Path, sys.argv[1:]))), indent=1, allow_nan=False))
