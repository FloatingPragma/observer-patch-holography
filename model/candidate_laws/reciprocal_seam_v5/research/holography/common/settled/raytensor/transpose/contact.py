"""A single terminal hit substitutes for the radial disagreement in a v5 tally clock."""

import argparse
import json
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.special import betainc

from ...scatter import path, phase, shells
from ...skywalk import kernel
from .. import experiment, panel

HERE = Path(__file__).parent
SEED = 202612171552
N = 2**26
CYCLES = 2**18
CAP = 512
TAIL = 32
# Each digit means a complete transposition on the indicated physical link.
SWAPS = "1215210346521325"
MIDDLE = tuple(int(e) for e in SWAPS for _ in range(2))
J = np.fliplr(np.diag([1, -1, -1, 1]))
CHECK = phase.check


def setup():
    reg = phase.setup()
    w = phase.raw(MIDDLE)
    CHECK(w @ path.BASIS, np.exp(-1j * phase.E * len(MIDDLE)) * path.BASIS @ J)
    for i in range(7):
        CHECK(phase.pulse((i,)).T, phase.pulse((i,)))
    v = path.prepare(0)
    CHECK(abs(path.BASIS[:, 0] @ v), 1)
    record = kernel.HERE / "receipt.json"
    assert (
        json.loads(record.read_bytes())["registration"]["manifest"] == reg["manifest"]
    )
    loop = (3, 4, 3, 3, 3)
    a = phase.raw(loop)[2:4, 2:4]
    b = phase.raw((2, 2) + phase.reverse(loop) + (2, 2))[2:4, 2:4]
    CHECK((b @ a).conj().T @ (b @ a), 5 / 8 * np.eye(2))
    return reg, sha256(record.read_bytes()).hexdigest()


def tally(rng, d, assembly):
    # Literal cycles. A simultaneous stop is assigned to D.
    gaps = np.zeros(CYCLES, dtype=np.int16)
    n = disagree = ties = 0
    blocks = []
    for i in range(1, CAP + 1):
        n += len(gaps)
        hit = rng.random(len(gaps)) < d
        gaps += rng.integers(2, size=len(gaps), dtype=np.int16) - rng.integers(
            2, size=len(gaps), dtype=np.int16
        )
        disagree += int(hit.sum())
        ties += int(((~hit) & (gaps == 0)).sum())
        gaps = gaps[(~hit) & (gaps != 0)]
        if not len(gaps) or i & (i - 1) == 0:
            blocks.append([i, disagree, ties, len(gaps), n])
        if not len(gaps):
            break
    # Retry from the beginning after setup or encoding misses.
    coding = int(rng.negative_binomial(n, 0.5))
    stock = int(rng.negative_binomial(n + coding, assembly))
    return {"setup_misses": stock, "launch_misses": coding, "stops": blocks}


def experiment_word(rng, code, assembly):
    # Detector columns are computed separately on the full eight-seat tree.
    w = phase.word(code)
    u, adj = phase.prepare_echo(w)
    tr = phase.raw(w[::-1])
    CHECK(tr, u.T)
    at = u @ path.prepare(0)

    def tape(v):
        probs = np.round(abs(v) ** 2, 12)
        CHECK(sum(probs), 1)
        probs = probs / probs.sum()
        hist = np.r_[1 - assembly, assembly / 2, assembly / 2 * probs]
        return rng.multinomial(N, hist).tolist()

    signs = [tape(phase.raw(path.analyze(axis)) @ at) for axis in "XYZ"]
    turn = phase.raw(MIDDLE) @ at
    out = tr @ turn
    d = round(float(abs(out[0]) ** 2), 12)
    assert 0 <= d <= 0.5
    return {
        "codes": list(code),
        "visits": len(w),
        "signs": signs,
        "D": tape(out),
        "adjoint": tape(adj @ turn),
        "cycles": tally(rng, d, assembly),
    }


def comparison(row):
    # Only recorded counts enter these comparisons.
    y = np.array(row["signs"])[:, 2:]
    n = y.sum(axis=1)
    z = 2 * y[:, :4].sum(axis=1) / n - 1
    e = np.sqrt(2 * TAIL / n) + 1e-10
    norms = [abs(z) + e, abs(z), np.maximum(0, abs(z) - e)]
    d = np.clip([(1 - v @ v) / 2 for v in norms], 0, 0.5)

    def bounds(key):
        a = row[key][2:]
        return [a[0] / sum(a), sqrt(TAIL / (2 * sum(a))) + 1e-10]

    # Survival at j is the central binomial probability times (1-d)^j.
    j = np.arange(CAP)
    c = np.r_[1, np.cumprod((2 * j[1:] - 1) / (2 * j[1:]))]
    live = c * (1 - d[:, None]) ** j
    H = live.sum(axis=1)
    stop = d * H
    second = live[0] @ (2 * j + 1)
    err = sqrt(2 * TAIL * second / CYCLES) + 2 * TAIL * CAP / (3 * CYCLES) + 1e-8
    _, mismatch, ties, left, cost = row["cycles"]["stops"][-1]
    assert mismatch + ties + left == CYCLES
    observed = cost / CYCLES
    return {
        "xyz": z.tolist(),
        "predicted_D": d.tolist(),
        "D": bounds("D"),
        "adjoint": bounds("adjoint"),
        "predicted_rate": (1 / H).tolist(),
        "capped_rate": [1 / (observed + err), 1 / observed, 1 / (observed - err)],
        "predicted_mismatch_stop": stop.tolist(),
        "mismatch_stop": [mismatch / CYCLES, sqrt(TAIL / (2 * CYCLES)) + 1e-8],
    }


def capped(d, cap):
    # E[min(T,M)] from the half-shape negative-binomial CDF.
    H = np.empty_like(d)
    H[d > 0] = betainc(0.5, cap, d[d > 0]) / np.sqrt(d[d > 0])
    j = np.arange(1, cap + 1)
    H[d == 0] = 2 * cap * np.prod(1 - 1 / (2 * j))
    beta = float(np.mean(H))
    alpha = float(np.mean(d * H))
    r2 = 1 - 2 * d
    return {
        "cap": cap,
        "inverse_duration": 1 / beta,
        "mismatch": alpha,
        "herald_mark": float(5 / 8 * d.mean() / alpha),
        "occupation_r2": float(np.mean(H * r2) / beta),
        "mismatch_r2": float(np.mean(H * d * r2) / alpha),
    }


def survey():
    v = kernel.candidates(np.random.default_rng(kernel.SEED), kernel.WORDS)
    u = shells.angular(v)
    d = abs((v * (v @ J)).sum(axis=1)) ** 2 / 2
    np.testing.assert_allclose(d, (1 - (u * u).sum(axis=1)) / 2, rtol=0, atol=3e-14)
    return {
        "words": len(v),
        "finite": [capped(d, h) for h in (CAP, 8192)],
        "mean_D": float(d.mean()),
        "mean_sqrt_D": float(np.sqrt(d).mean()),
        "zero": int(sum(d == 0)),
    }


def run():
    reg, control = setup()
    rng = np.random.default_rng(SEED)
    trials = []
    for code in [*phase.codes(), *panel.CODES, ()]:
        tape = experiment_word(rng, code, reg["probability"])
        tape["reader"] = comparison(tape)
        trials.append(tape)
    return {
        "registration": reg,
        "scatter_sha256": phase.PIN,
        "skywalk_sha256": control,
        "seed": SEED,
        "launches": N,
        "cap": CAP,
        "clock_cycles": CYCLES,
        "tail": TAIL,
        "swaps": SWAPS,
        "survey": survey(),
        "rows": trials,
    }


if __name__ == "__main__":
    opts = argparse.ArgumentParser()
    opts.add_argument("--write", action="store_true")
    save = opts.parse_args().write
    data = run()
    dest = HERE / "counts.json"
    if save:
        dest.write_text(json.dumps(data, indent=2) + "\n")
    else:
        experiment.replay(data, json.loads(dest.read_text()))
    print(data["survey"])
    for row in data["rows"]:
        print(row["visits"], row["reader"])
