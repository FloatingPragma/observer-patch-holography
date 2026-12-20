"""The four registered L0 offer controls. All analyses use delivered reports."""

import json
from pathlib import Path
import sys

import numpy as np

from . import exchange, forecast, packet, records, turn

BOOK = packet.HERE / "survey_receipts.json"
DATA = packet.HERE / "survey.npz"
MASKS = {"10": [3, 10], "both": [3, 9, 10]}


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(exchange.BOOK),
        design=packet.digest(packet.HERE / "SURVEY_PLAN.md"),
        masks=MASKS,
        phase=list(exchange.SETTINGS["pi"]),
        seed=int(turn.TARGET[0]),
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for key, mask in MASKS.items():
            rows[key], x = packet.settle(
                base,
                int(turn.TARGET[0]),
                phase=exchange.SETTINGS["pi"],
                exchange=tuple(mask),
            )
            arrays.update({key + "_" + name: v for name, v in x.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or set(cases) != set(MASKS):
        raise ValueError("changed controls")
    arms = {"none": dict(turn.load())["pi"], "9": dict(exchange.load())["pi"]}
    with np.load(DATA, allow_pickle=False) as f:
        for key in MASKS:
            info, tape, hand = packet.unpack(f, key)
            row = cases[key]
            if row["writes"] != info["passes"] or [
                s["receiver"] for s in row["seals"]
            ] != [0, 19]:
                raise ValueError("wrong delivery")
            arms[key] = (info, tape, hand)
    for arm in arms.values():
        records.verify(*arm)
    return arms


if __name__ == "__main__" and len(sys.argv) > 1:
    generate(Path(sys.argv[1]))
