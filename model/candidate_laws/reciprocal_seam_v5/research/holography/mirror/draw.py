"""Draw independent terminal occupations. The held generator requires a frozen forecast."""

import json
import sys
from pathlib import Path

import numpy as np

from ..receivers.stream import digest
from . import instrument as ins
from .registration import level202

PLAN = "da9b0170d73a9f407ce0bf1d8128f3b6aaba6a5788b0a89cad616e5cbc6e5673"
ROOT = Path(__file__).resolve().parent
SHOTS = 1 << 36
FROZEN = (
    "PLAN.md",
    "sites.json",
    "registration.py",
    "instrument.py",
    "draw.py",
    "decoder.py",
    "train.json",
    "prediction.json",
)


def draw(stage):
    assert __debug__ and digest(ROOT / "PLAN.md") == PLAN
    assert level202() == json.loads((ROOT / "sites.json").read_text())["level202"]
    rng = np.random.default_rng(2026121710 + int(stage == "held"))

    def bank(cases, early=True):
        p = ins.expected(cases, early)
        assert np.all((0 <= p) & (p <= 1))
        return rng.binomial(SHOTS, p.astype(float)).tolist()

    if stage == "train":
        return {
            "shots": SHOTS,
            "cal_in": bank(ins.CAL),
            "cal_out": bank(ins.CAL, False),
            "test_in": bank(ins.HELD),
        }
    if stage != "held":
        raise ValueError(stage)
    assert json.loads((ROOT / "freeze.json").read_text()) == pins()
    return {"shots": SHOTS, "test_out": bank(ins.HELD, False)}


def pins():
    return {name: digest(ROOT / name) for name in FROZEN}


if __name__ == "__main__":
    stage = sys.argv[1]
    data = pins() if stage == "freeze" else draw(stage)
    target = ROOT / (stage + ".json")
    with target.open("x") as out:
        out.write(json.dumps(data, indent=1 if stage == "freeze" else None) + "\n")
    print(target.name, digest(target))
