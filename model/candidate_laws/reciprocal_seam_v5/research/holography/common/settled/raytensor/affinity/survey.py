"""Full unpooled sign counts and separate return experiments on World fork 204."""

import argparse
import json
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np

from ..coincidence import centred as c
from ..coincidence import forecast as f
from ..coincidence import reader as m
from ..coincidence import reference as ref

SKY = m.panel.sky
SEED = 202612171601
FILE = Path(__file__).with_name("counts.json")
Y = m.APERTURES[-1]
S2 = float(1 - Y @ Y)
BASE = np.array([sqrt(15) / 4] * 2 + [(sqrt(35) + sqrt(3)) / 8])
ERR = sqrt(32 / (2 * m.N)) + 5e-12
BOX = np.arange(-1, 2)


def input_sign(axis, tilt):
    # Explicit mixture of native heralded poles. Prepare afresh on each open gate.
    effects = SKY.effects(True, axis)
    p = 0.0
    for pole, sign, weight in (
        ("Z", 1, 0.5),
        (axis, tilt, 0.25),
        ("Z", 1, 0.125),
        ("Z", -1, 0.125),
    ):
        v = SKY.prepare(pole, sign)[2:4]
        p += weight * float((v.conj() @ effects[0] @ v).real)
    assert abs(8 * p - round(8 * p)) < 1e-12
    return round(8 * p) / 8


def histogram(rng, prob, rate, sign):
    confirm = prob**2 + (1 - prob) ** 2
    n = m.L
    reps = m.REPS
    used = 2 * (rng.negative_binomial(n, confirm, size=reps) + n)
    losses = [
        sum(map(int, rng.negative_binomial(used, float(m.uniform.P)))) for _ in range(2)
    ]
    g = rng.binomial(n, rate, size=reps)
    both = rng.binomial(g, sqrt(S2 / 2))
    opened = rng.binomial(both, prob**2 / confirm) + rng.binomial(n - both, 0.5)
    plus = rng.binomial(opened, sign)
    return {
        "labels": sum(map(int, used)),
        "losses": losses,
        "coincidences": int(both.sum()),
        "bins": [int(plus.sum()), int((opened - plus).sum()), int((n - opened).sum())],
    }


def marks(rng, q):
    # Independent identical copies. Keep each direction's geometric competition
    # with first return, thinning survivors for joint success.
    size = np.full(m.REPS, m.L, dtype=np.int64)
    rows = []
    for _ in range(3):
        live = size.copy()
        size.fill(0)
        attempts = 0
        for i in range(1, 65):
            attempts += int(live.sum())
            hit = rng.binomial(live, q)
            size += hit
            live -= hit
            live -= rng.binomial(live, 1 / (2 * i))
            if not live.any():
                break
        rows.append([int(size.sum()), attempts, int(live.sum())])
    return rows


def run():
    ref.registration()
    m.uniform.hardware()
    SKY.pulse_checks()
    tape = (m.ROOT / "reference.json").read_bytes()
    rate = ref.interval(json.loads(tape)["dwell"])[1]
    index = 7
    p = m.source(m.panel.settings()[index], "sharp", Y, c.GAIN, central=True)
    assert abs(p - 0.5) < 1e-5
    rng = np.random.default_rng(SEED)
    banks = []
    for prob in (p, 1 - p):
        panel = [
            [histogram(rng, prob, rate, input_sign(i, s)) for s in (1, -1)]
            for i in SKY.AXES
        ]
        weight = rate * sqrt(S2 / 2)
        # Fresh one-label control. Marginalize both flags.
        single = rng.binomial(m.L, 0.5 + weight * (prob - 0.5), size=m.REPS)
        q = 0.5 + weight * (prob**2 / (prob**2 + (1 - prob) ** 2) - 0.5)
        banks.append(
            {
                "signs": panel,
                "single_label": int(single.sum()),
                "marks": marks(rng, round(q, 14)),
            }
        )
    return {
        "seed": SEED,
        "sha256": ref.SHA,
        "reference": sha256(tape).hexdigest(),
        "centred": sha256((m.ROOT / "centred.json").read_bytes()).hexdigest(),
        "gain": str(m.equal.D),
        "index": index,
        "y": Y.tolist(),
        "bank": m.N,
        "banks": banks,
    }


def ratio(pair, base):
    # Bound each square-root difference before squaring, including blanks.
    a, b = (np.array(h["bins"]) / m.N for h in pair)
    diff = np.sqrt(a[:, None] + BOX * ERR) - np.sqrt(b[:, None] - BOX * ERR)
    mid = diff[:, 1]
    e = np.max(abs(diff - mid[:, None]), axis=1)
    return (np.maximum(0, abs(mid[:, None]) + BOX * e) ** 2).sum(axis=0) / (
        1 - base
    ) + BOX * 1e-12


def summarise(table):
    held = f.load("centred.json")
    assert held["manifest"] == table["sha256"] == ref.SHA
    assert held["reference"] == table["reference"]
    assert (
        table["centred"] == sha256((m.ROOT / "centred.json").read_bytes()).hexdigest()
    )
    output = []
    for bank, ind in zip(
        table["banks"], held["sharp"][table["index"]][-1], strict=True
    ):
        ratios = np.array(
            [ratio(pair, b) for pair, b in zip(bank["signs"], BASE, strict=True)]
        )
        answers = dict(zip(SKY.AXES, ratios, strict=True))
        answers.update(
            clock=2 * f.aperture(ind, S2, "clock"),
            angle=2 * f.aperture(ind, S2, "angle"),
            one_label=2 * (bank["single_label"] / m.N + BOX * ERR),
        )
        for k, (count, _, _) in enumerate(bank["marks"], 1):
            answers[f"mark{k}"] = (count / m.N + BOX * ERR) * sqrt(2) ** k
            answers[f"gram{k}"] = np.sqrt(np.prod(ratios[:k], axis=0)) + BOX * 1e-12
        output.append(answers)
    return {k: f.interval(1e6 * (a - output[1][k][::-1])) for k, a in output[0].items()}


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--write", action="store_true")
    record = run()
    if arg.parse_args().write:
        FILE.write_text(json.dumps(record, indent=2) + "\n")
    else:
        assert record == json.loads(FILE.read_bytes())
    print(json.dumps(summarise(record), indent=2))
