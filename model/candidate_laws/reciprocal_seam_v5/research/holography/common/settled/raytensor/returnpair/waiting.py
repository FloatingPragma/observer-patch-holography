"""Obtain a scalar reading from the cost of D comparisons before a first +1."""

import argparse
import json
from hashlib import sha256
from math import sqrt

import numpy as np

from . import experiment as e
from . import read

N = 2**36
CAP = 256
SEED = 202612171613
CASES = ((0, 1, 0), (0, 1, 1), (0, 1, 2), (1, 2, 1), (0, 0, 0), (0, 2, 2))


def walk(rng, k, twirl, hit, control):
    # Reduce a service to its no-tick answer. Marginalize independent stops.
    q = 0.5**k
    return tally(
        rng, q, 0.8 * q * twirl, 0.1 * hit * (1 if control else (1 + q * q)), N
    )


def tally(rng, q, up_rate, down_rate, size):
    p_up = round(up_rate, 13)
    p_down = round(down_rate, 13)
    admitted = rng.binomial(size, q)
    live = np.array([admitted], dtype=np.int64)
    tape = []
    cost = 0
    for n in range(1, CAP + 1):
        cost += int(live.sum())
        up = rng.binomial(live, p_up)
        down = rng.binomial(live - up, p_down / (1 - p_up))
        remain = live - up - down
        live = np.r_[remain, 0]
        live[1:] += down
        live[:-2] += up[1:]
        if n & (n - 1) == 0:
            tape.append([n, cost, int(live.sum()), int(live @ np.arange(1, n + 2))])
    return {
        "attempted": size,
        "started": admitted,
        "dyadic": tape,
        "live": live.tolist(),
    }


def run():
    old = read.receipt()
    reg, _ = e.c.setup()
    assert old["manifest"] == reg["manifest"]
    words = json.loads((e.c.HERE / "counts.json").read_text())["rows"]
    raw = e.c.phase.raw
    basis = e.c.path.prepare(0)
    w = [e.c.phase.word(row["codes"]) for row in words[:3]]
    mids = e.middle()

    def chance(i, j):
        left = raw(w[i][::-1])
        right = raw(w[j]) @ basis
        return np.array([abs((left @ m @ right)[0]) ** 2 for m in mids])

    def disagreement(i):
        d = chance(i, i)[0]
        assert 0.12 < d < 0.3
        # Roundoff of this finite sum dominates the geometric tail.
        c = 1.0
        live = 1.0
        hit = 0.0
        for step in range(512):
            hit += live * c * d
            live *= 1 - d
            c *= (2 * step + 1) / (2 * step + 2)
        return hit

    rng = np.random.default_rng(SEED)
    result = []
    for i, j, k in CASES:
        hit = disagreement(i) * disagreement(j)
        twirl = chance(i, j).mean()
        result.append(
            {
                "pair": [i, j, k],
                "both": walk(rng, k, twirl, hit, False),
                "one": walk(rng, k, twirl, hit, True),
            }
        )
    return {
        "manifest": reg["manifest"],
        "seed": SEED,
        "rows": result,
        "pilot_sha": sha256((e.HERE / "receipt.json").read_bytes()).hexdigest(),
    }


def estimate(record, size=N, normalization=10):
    # Wald at a bounded stopping time, including the independent initial gate.
    m, L, _, remaining = record["dyadic"][-1]
    assert m == CAP and record["attempted"] == size
    cost = L / size + read.AX * m * (sqrt(32 / (2 * size)) + 1e-11)
    scored = (record["started"] - remaining) / size
    forward = scored + read.AX * (m + 1) * (sqrt(32 / (2 * size)) + 1e-11)
    q = read.box(size, record["started"])
    drift = np.sort((forward[:, None] / cost[None, :]).ravel())
    if forward[0] <= 0:
        return {"drift": [float(drift[0]), float(drift[-1])]}
    return {
        "scalar": (q * cost / (normalization * forward[::-1])).tolist(),
        "capped": L / (normalization * size),
    }


def report(data):
    Z = read.geometry(read.receipt())
    result = []
    for row in data["rows"]:
        i, j, k = row["pair"]
        z = Z[i, j + 7 * k]
        prediction = (1 / (1 - z)).tolist() if z[-1] < 1 else z.tolist()
        result.append(
            [row["pair"], prediction, estimate(row["both"]), estimate(row["one"])]
        )
    return result


if __name__ == "__main__":
    cmd = argparse.ArgumentParser()
    cmd.add_argument("--write", action="store_true")
    receipt = run()
    p = e.HERE / "waiting.json"
    if cmd.parse_args().write:
        p.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    else:
        assert json.loads(p.read_text()) == receipt
    for item in report(receipt):
        print(*item)
