"""Measure two gated AC clocks and the complementary angular comparisons."""

import argparse
import json
from hashlib import sha256
from math import sqrt

import numpy as np

from .. import panel, uniform
from ..matter import equal
from . import reference as ref

SEED = 202612171544
ROOT = ref.ROOT
N = 2**60
L = 2**50
REPS = N // L
APERTURES = np.vstack([np.zeros(3), 0.8 * np.eye(3), np.array([7.0, 7.0, -7.0]) / 16])
MODES = ("sharp", "independent", "shuffle")


def source(f, case, y, gain, *, central=False):
    """One hidden pilot, two fresh gate copies. Independent discards as in EQUAL."""
    received, raw = panel.observe(f, case == "independent")
    keep = gain / float(f.gain)
    assert 0 < keep <= 1
    v, w, _ = panel.design()
    pass2 = (keep * received) ** 2
    means = (keep * (v @ raw) / 3) ** 2
    law = np.column_stack(
        [(pass2 - means) / 2, np.full(len(v), 1 - pass2), (pass2 + means) / 2]
    )
    assert law.min() >= -1e-13
    ticket = uniform.gate(y, v) / float(uniform.P)
    assert abs(ticket @ w - 1) < 1e-13
    local = (w if case == "shuffle" else w * ticket) @ law
    other = w @ law
    if central and case != "shuffle":
        ref_ticket = uniform.gate(np.zeros(3), v) / float(uniform.P)
        assert abs(ref_ticket @ w - 1) < 1e-13
        other = (w * ref_ticket) @ law
    score = np.arange(3) - 1
    decision = 0.5 + (score[:, None] - score[None, :]) / 4
    return round(float(other @ decision @ local), 14)


def renewal(rng, p_disagree):
    # An independent bank of N cycles. At the first return count a simultaneous
    # disagreement as the latter. Hold all sign and reset rules fixed.
    left = np.full(REPS, L, dtype=np.int64)
    n = miss = 0
    blocks = []
    j = 0
    while left.any():
        j += 1
        n += int(left.sum())
        a = rng.binomial(left, p_disagree)
        left -= a
        b = rng.binomial(left, 1 / (2 * j))
        left -= b
        miss += int(b.sum())
        if j & (j - 1) == 0 or not left.any():
            blocks.append([j, int(left.sum()), miss])
    return {"pairs": n, "hit": N - miss, "checkpoints": blocks}


def exposure(rng, p, pair_rate, s):
    # A fresh slot from the independent reference report and one local terminal.
    # Complete the confirmation even when it will be replaced by a fair sign.
    confirm = p * p + (1 - p) ** 2
    retries = rng.negative_binomial(L, confirm, size=REPS)
    attempts = 2 * (retries + L)
    loss = rng.negative_binomial(attempts, float(uniform.P))
    global_mark = rng.binomial(L, pair_rate, size=REPS)
    coincident = rng.binomial(global_mark, s / sqrt(2))
    agree = rng.binomial(coincident, p * p / confirm)
    fair = rng.binomial(L - coincident, 0.5)
    openings = agree + fair
    # A randomly chosen transverse direction of tilt ±1/2, then two terminal bins.
    # At the negative tilt reverse the sign before counting it.
    positive = rng.binomial(openings, 0.75)
    return {
        "offers": sum(map(int, attempts)),
        "gate_losses": sum(map(int, loss)),
        "reference_marks": int(global_mark.sum()),
        "both": int(coincident.sum()),
        "confirmed_active": int(agree.sum()),
        "fair_active": int(fair.sum()),
        "signs": [int(positive.sum()), int((openings - positive).sum())],
    }


def trial(rng, f, case, y, gain, rate, extra=False, *, central=False):
    s = sqrt(1 - float(y @ y))
    p = source(f, case, y, gain, central=central)
    out = []
    for prob in [p, 1 - p]:
        # Independent implementation of the confirmation by solving the restart.
        active = prob**2 / (1 - 2 * prob * (1 - prob))
        chance = rate * s / sqrt(2)
        opened = round(0.5 + chance * (active - 0.5), 14)
        row = {
            "angle": exposure(rng, prob, rate, s),
            "clock": renewal(rng, round(opened * s**2 / 2, 14)),
        }
        if central:
            batch, tail = divmod(row["angle"]["offers"], REPS)
            pieces = batch + (np.arange(REPS) < tail)
            costs = rng.negative_binomial(pieces, float(uniform.P))
            row["angle"]["central_losses"] = sum(map(int, costs))
        if extra:
            row["two_gates"] = renewal(rng, round(opened**2 * s**2 / 2, 14))
            row["single"] = int(
                rng.binomial(L, 0.5 + chance * (prob - 0.5), size=REPS).sum()
            )
        out.append(row)
    return out


def run():
    ref.registration()
    data = (ROOT / "reference.json").read_bytes()
    reference = json.loads(data)
    assert reference["manifest"] == ref.SHA
    rate = ref.interval(reference["dwell"])[1]
    rng = np.random.default_rng(SEED)
    words = panel.settings()
    assert min(f.gain for f in words) == equal.D
    uniform.hardware()
    centre = {
        c: [trial(rng, f, c, APERTURES[0], float(equal.D), rate) for f in words]
        for c in MODES
    }
    rest = [trial(rng, words[0], "sharp", y, 1.0, rate, True) for y in APERTURES]
    return {
        "seed": SEED,
        "manifest": ref.SHA,
        "reference": sha256(data).hexdigest(),
        "bank": N,
        "gain": str(equal.D),
        "centre": centre,
        "rest": rest,
    }


if __name__ == "__main__":
    cmd = argparse.ArgumentParser()
    cmd.add_argument("--write", action="store_true")
    receipt = run()
    p = ROOT / "marks.json"
    if cmd.parse_args().write:
        p.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    else:
        assert json.loads(p.read_text()) == receipt
    print(receipt["reference"], receipt["bank"])
