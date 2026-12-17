"""Draw fresh terminal questions from the certified line releases."""

import argparse
from functools import cache
import json
from pathlib import Path

import numpy as np

from . import line

HERE = line.HERE
OUTPUT = HERE / "signals.json"
SEED = 202612171819
TRIALS = 2**48
SPEED = 2**30
DELAYS = 20
STOPS = 8


@cache
def delay(n):
    width = n*n//6
    law = np.ones(width)/width
    p = np.ones(1)
    for _ in range(DELAYS):
        p = np.convolve(p, law)
    return width, p


def placements(u, last):
    """No detector acts between the sharp launch and the terminal stop."""
    n = len(u)
    state = np.eye(n, dtype=complex)[0]
    out = np.empty((last+1, n))
    for t in range(last+1):
        out[t] = abs(state)**2
        state = u @ state
    np.testing.assert_allclose(out.sum(axis=1), 1, atol=1e-10, rtol=0)
    return out


def windows(prob, width, p):
    return np.array([p @ prob[j*width:j*width+len(p)] for j in range(STOPS)])


def answers(u):
    width, p = delay(len(u))
    last = (STOPS-1)*width+len(p)-1
    prob = placements(u, last)
    return windows(prob, width, p), prob[:44]


def velocity(rng, prob, period):
    # Repeat the original P and Q questions. Retain the sufficient first
    # moments and the last distribution. Each raw rate has its own copies.
    rows = np.arange(5, 44)
    n = prob.shape[1]
    cal = line.v.calibrations(n)
    out = {}
    for key, (d, b) in cal.items():
        p = np.clip(prob[rows] @ d, 0, 1)
        w = np.rint(b @ np.arange(n)).astype(np.int64)
        counts = rng.binomial(SPEED, np.round(p, 10))
        out[key] = dict(moment=(counts @ w).tolist(), last=counts[-1].tolist())
    return dict(period=period, services=rows.tolist(), panels=out)


def rates(root=None):
    for key, period, matrix in line.releases(root):
        prob, motion = answers(matrix)
        stock = dict(line.runs())[key]
        # Q sees whether a contact contains the mark. On a nonzero
        # contrast it can instead read a changed electric field.
        q = line.v.dynamics.Q
        charged = q[stock["tag"]] != q[stock["background"]]
        panel = dict(P=prob, Q=prob[:, 1:]+prob[:, :-1])
        if charged:
            panel["E"] = np.cumsum(prob[:, :0:-1], axis=1)[:, ::-1]
        yield key, period, panel, motion


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    shots, motion = {}, {}
    for key, period, panel, prob in rates(root):
        sampled = {}
        for tag, x in panel.items():
            assert np.min(x) >= -1e-10 and np.max(x) <= 1+1e-10
            counts = rng.binomial(TRIALS, np.clip(np.round(x, 10), 0, 1))
            sampled[tag] = counts.tolist()
        shots[key] = dict(period=period, readings=sampled)
        if key.startswith("sphere96") and key.rsplit("_", 1)[-1] not in ("opposite", "regular"):
            assert period == 5
            motion[key] = velocity(rng, prob, period)
    return dict(openings=line.register(), seed=SEED, trials=TRIALS, speed_trials=SPEED,
                velocity=motion, shots=shots)


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "shots"}, indent=1)
    rows = []
    for key, shot in doc["shots"].items():
        block = []
        for name, table in shot["readings"].items():
            lines = ",\n".join("     "+json.dumps(row) for row in table)
            block.append(f'    "{name}": [\n'+lines+"\n    ]")
        rows.append(f'  "{key}": {{"period": {shot["period"]}, "readings": {{\n'
                    +",\n".join(block)+"\n  }}")
    return head[:-2]+',\n "shots": {\n'+",\n".join(rows)+"\n }\n}\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    text = render(experiment(args.collider))
    if args.write:
        OUTPUT.write_text(text, encoding="utf-8", newline="\n")
    else:
        if text != OUTPUT.read_text(encoding="utf-8"):
            raise ValueError("Check replay rounding and the independent frequency intervals")
    print("Line release and clocks agree with the receipt")
