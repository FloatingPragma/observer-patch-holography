"""Close the local comparison at homes 16 and 17 under seven supplied controls."""

import json
from pathlib import Path
import sys

import numpy as np

from . import packet, records, survey, turn

BOOK = packet.HERE / "prefix_receipts.json"
DATA = packet.HERE / "prefix.npz"
PHASES = {"zero": None, "plus": (10, np.pi / 2), "minus": (10, -np.pi / 2)}
MASK = {"none": None, "9": (3, 9), "10": (3, 10), "both": (3, 9, 10)}
CONFIG = {key: (survey.exchange.SETTINGS["pi"], swap) for key, swap in MASK.items()}
CONFIG.update({key: (p, MASK["both"]) for key, p in PHASES.items()})


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(survey.BOOK),
        design=packet.digest(packet.HERE / "PREFIX_PLAN.md"),
        service=packet.digest(packet.HERE / "packet.py"),
        seed=int(turn.TARGET[0]),
        settings=json.loads(json.dumps(CONFIG)),
    )


def generate(repo):
    old = survey.load()
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for key, (phase, mask) in CONFIG.items():
            rows[key], x = packet.settle(
                base,
                int(turn.TARGET[0]),
                phase=phase,
                exchange=mask,
                extra=(11, 16, 17),
            )
            if key in old:
                info, tape, hand = old[key]
                if json.loads(x["info"].item()) != info:
                    raise ValueError("different journals")
                for k, v in dict(**tape, hand=hand).items():
                    np.testing.assert_array_equal(x[k], v, strict=True)
            else:
                arrays.update({key + "_" + name: v for name, v in x.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or set(cases) != set(CONFIG):
        raise ValueError("changed controls")
    arms = survey.load()
    with np.load(DATA, allow_pickle=False) as f:
        for key in PHASES:
            arms[key] = packet.unpack(f, key)
    for key, arm in arms.items():
        row = cases[key]
        if (
            row["writes"] != arm[0]["passes"]
            or [s["receiver"] for s in row["seals"]] != [0, 19, 11, 16, 17]
            or len({s["active_sha256"] for s in row["seals"]}) != 1
        ):
            raise ValueError("different deliveries")
        records.verify(*arm)
    return arms


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
