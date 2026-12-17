"""Two-time binary comparisons on the v5 guide and predictions from central counts."""

import argparse
import json
from functools import cache
from itertools import combinations, product
from pathlib import Path

import numpy as np

from ...receivers import stream
from .. import check, decoder, phase
from .. import instrument as ins

HERE = Path(__file__).resolve().parent
CAL = tuple(product(("V", "P0", "R0", "P1", "P2"), repeat=2))
HELD = phase.HELD
DATES = list(product(range(1, 13), (1, 3)))
N = len(DATES)
PAIRS = list(combinations(range(N), 2))
SHOTS = phase.SAMPLES


def read(name):
    return json.loads((HERE / f"{name}.json").read_text())


def write(name, obj):
    (HERE / f"{name}.json").write_text(json.dumps(obj, separators=(",", ":")) + "\n")


def verify():
    assert phase.signature() == check.load("primary_freeze")
    inputs = check.load("sites")["level202"]
    assert inputs["manifest_sha256"] == stream.PIN
    stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    assert inputs["stations"][:5] == [
        1597151115,
        1597151113,
        1597151118,
        1597151119,
        1597151117,
    ]
    assert inputs["priorities"][:4] == sorted(inputs["priorities"][:4])
    assert len(CAL) == 25 and len(HELD) == 33 and N + len(PAIRS) == 300
    return inputs


@cache
def launch(key):
    if key == "V":
        return check.launch("vac")
    if key.startswith("R"):
        # A primary at the spare gives equal occupations of F and S on unread tapes.
        return (check.launch("F" + key[1:]) + check.launch("S" + key[1:])) / 2
    return check.launch(key)


@cache
def effects():
    """First columns are occupation effects. Others are equal-outcome effects."""
    ids = [i + j for i, j in product((0, 2, 1), (0, 8, 16))]
    u = np.eye(32, dtype=complex)
    pivots = []
    for _ in range(12):
        for edge in ins.FIVE:
            u = ((1 - 1j) * u + (1 + 1j) * u[ins.route(5, *edge)]) / 2
        for site in (1, 3):
            sign = np.array([1 if w & (1 << site) else -1 for w in range(32)])
            pivots.append((u.conj().T @ (sign[:, None] * u))[:, ids])
    J = np.eye(9, dtype=complex)
    single = [(J + z[ids]) / 2 for z in pivots]
    eq = []
    for i, j in PAIRS:
        a = pivots[i].conj().T @ pivots[j]
        eq.append((2 * J + a + a.conj().T) / 4)
    return np.array(single + eq)


def means(menu):
    initial = np.array([np.kron(launch(l), launch(r)) for l, r in menu])
    answer = np.einsum("tij,kji->kt", effects(), initial)
    assert np.max(abs(answer.imag)) < 1e-12
    assert answer.real.min() > -1e-12 and answer.real.max() < 1 + 1e-12
    return answer.real.clip(0, 1)


def counts(menu, seed):
    return np.random.default_rng(seed).binomial(SHOTS, means(menu)).tolist()


def forecast(train):
    """The existing screen plus the calibration answer bank, without held arm data."""
    raw = check.load("primary_train")
    assert raw["shots"] == SHOTS
    # The existing decoder accepts exactly 29 outputs. Repeated columns in
    # the final block are thrown away. Nothing in the inverse uses held answers.
    frozen = check.load("primary_forecast")
    names = ("predictions", "allowance_billionths")
    out = {name: [[] for _ in HELD] for name in names}
    for first in range(0, 300, 29):
        bank = [[r[i % 300] for i in range(first, first + 29)] for r in train]
        fit = decoder.fit({**raw, "cal_out": bank})
        assert fit["inverse"] == frozen["inverse"]
        assert fit["prediction_unit"] == frozen["prediction_unit"]
        for name in names:
            for i, row in enumerate(fit[name]):
                out[name][i].extend(row[: 300 - first])
    out["unit"] = frozen["prediction_unit"]
    return out


def hashes():
    return {
        p: stream.digest(HERE / p)
        for p in ["PLAN.md", "readings.py", "train.json", "forecast.json"]
    }


def main(stage):
    verify()
    if stage == "train":
        data = counts(CAL, 2026121735)
        write("train", data)
        write("forecast", forecast(data))
        write("seal", hashes())
    if stage == "held":
        assert hashes() == read("seal")
        write("held", counts(HELD, 2026121736))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("train", "held"))
    main(parser.parse_args().stage)
