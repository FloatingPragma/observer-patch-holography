"""Repeat the twelve matched comparisons with separate detector errors."""

from pathlib import Path
import json
import sys
from unittest.mock import patch

import numpy as np

from .. import packet, records, law
from . import ordinary, forecast

HERE = Path(__file__).parent
BOOK = HERE / "fresh_receipts.json"
DATA = HERE / "fresh.npz"


class Inputs(ordinary.Inputs):
    def __init__(self, job, arm, when):
        super().__init__(job)
        self.arm = arm
        self.when = when
        self.instrument = []

    def start(self, seed):
        if seed == [int(self.job[0]), 638] and self.arm == 0:
            return np.random.default_rng(seed)
        rng = super().start(seed)
        if seed != int(self.job[0]):
            return rng
        _, a, s = self.job[:3]
        draws = np.random.default_rng([20261220, 184, seed, a + 1, s, self.arm])
        self.instrument.append([])
        measured = self.instrument[-1]
        target = self.when

        class Reader:
            current = 0

            def __getattr__(self, attr):
                return getattr(rng, attr)

            def normal(self, *, size):
                values = rng.normal(size=size)
                if size == (2, 30):
                    self.current += 1
                elif self.current == target:
                    measured.append(size)
                    return draws.normal(size=size)
                return values

        return Reader()


def pins():
    return dict(
        **packet.pin(),
        forecasts=packet.digest(forecast.BOOK),
        parent=packet.digest(ordinary.BOOK),
        driver=packet.digest(Path(__file__)),
        earlier=packet.digest(HERE / "ordinary.py"),
        service=packet.digest(packet.HERE / "packet.py"),
    )


def generate(repo):
    cases = {}
    arrays = {}
    targets = forecast.targets()
    with packet.collider(repo) as base:
        for job in ordinary.jobs():
            name = ordinary.name(job)
            if name not in targets:
                continue
            row = targets[name]
            extra = () if row["site"] in (0, 19) else (row["site"],)
            for arm in (0, 1):
                key = name + str(arm)
                inp = Inputs(job, arm, row["write"])
                with patch.object(law, "np", inp):
                    meta, arr = packet.settle(base, int(job[0]), extra=extra)
                if inp.instrument != [[(12, 4), 30]] * 2 or (
                    arm and len(inp.seen) != 2
                ):
                    raise ValueError("fresh measurement not taken twice")
                cases[key] = meta
                arrays.update({key + "_" + k: v for k, v in arr.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=cases), arrays)


def load():
    meta = json.loads(BOOK.read_text())
    rows = meta.pop("cases")
    targets = forecast.targets()
    if meta != dict(**pins(), file=packet.digest(DATA)) or set(rows) != {
        s + a for s in targets for a in "01"
    }:
        raise ValueError("wrong receipts")
    with np.load(DATA, allow_pickle=False) as f:
        for name, r in targets.items():
            arms = []
            for x in "01":
                key = name + x
                i, t, h = packet.unpack(f, key)
                q = rows[key]
                if (
                    q["writes"] != len(h)
                    or len(h) < r["write"]
                    or q["law"] != law.LAW
                    or {s["receiver"] for s in q["seals"]} != {0, 19, r["site"]}
                    or len({s["active_sha256"] for s in q["seals"]}) != 1
                ):
                    raise ValueError("wrong active deliveries")
                records.verify(i, t, h)
                arms.append((i, t, h))
            yield name, arms


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
