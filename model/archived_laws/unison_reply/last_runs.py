"""Separate first-write forecasts from scoring and comparisons with Thread."""

import json
from pathlib import Path
import sys

import numpy as np

from . import last, packet

BOOK = packet.HERE / "last_receipts.json"
DATA = packet.HERE / "last.npz"
PREDICTIONS = packet.HERE / "last_predictions.json"


def openings():
    """Read just the original public preparation before any offer or repair."""
    accepted, rejected = {}, []
    seed = 2000001
    while len(accepted) < 20:
        rng = np.random.default_rng(seed)
        q = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=20)]
        a = rng.permutation(20).tolist().index(0)
        if q[a] != 1 and 0 in q and 2 in q:
            accepted[str(seed)] = a
        else:
            rejected.append(seed)
        seed += 1
    return accepted, rejected


def pins():
    return dict(
        **packet.pin(),
        functions={
            k: packet.digest(packet.HERE / k)
            for k in ("LAST_PLAN.md", "last.py", "packet.py")
        },
    )


def call(arm):
    row = last.local(*arm)
    return dict(input=row, forecast=last.predict(row))


def generate(repo):
    rows, arrays, calls = {}, {}, {}
    selected, rejected = openings()
    faces = packet.law.sphere.sphere(0).tolist()
    neighbors = packet.law.sphere.adjacency(faces)
    with packet.collider(repo) as base:
        for key, a in selected.items():
            extra = tuple(i for i in [a, *neighbors[a]] if i not in (0, 19))
            for label in ("reply", "thread"):
                name = label + key
                rows[name], x = packet.settle(
                    base, int(key), control=label == "thread", extra=extra
                )
                arrays.update({name + "_" + k: v for k, v in x.items()})
                if label == "reply":
                    info = json.loads(x["info"].item())
                    calls[key] = call((info, x, x["hand"]))
                    if calls[key]["input"]["a"] != a or info["initial_loads"][a] == 1:
                        raise ValueError("opening mismatch")
                    if not calls[key]["forecast"]["eligible"]:
                        break
    packet.save(BOOK, DATA, dict(**pins(), cases=rows, rejected=rejected), arrays)
    expected = json.dumps(calls, indent=1, allow_nan=False) + "\n"
    if not PREDICTIONS.exists():
        PREDICTIONS.write_text(expected)
    if PREDICTIONS.read_text() != expected:
        raise ValueError("changed forecasts")


def load():
    selected, rejected = openings()
    calls = json.loads(PREDICTIONS.read_bytes())
    book = json.loads(BOOK.read_bytes())
    cases = book.pop("cases")
    if book != dict(**pins(), rejected=rejected, file=packet.digest(DATA)) or list(
        calls
    ) != list(selected):
        raise ValueError("changed trials")
    expected = {"reply" + k for k in selected} | {
        "thread" + k for k in selected if calls[k]["forecast"]["eligible"]
    }
    if set(cases) != expected:
        raise ValueError("missing trial")
    with np.load(DATA, allow_pickle=False) as f:
        for key, a in selected.items():
            arms = {}
            for label in ("reply", "thread"):
                name = label + key
                if name not in expected:
                    continue
                arm = packet.unpack(f, name)
                info = arm[0]
                if info["ballots"][a] != 0 or info["initial_loads"][a] == 1:
                    raise ValueError("wrong observer")
                meta = cases[name]
                seals = meta["seals"]
                if (
                    meta["writes"] != info["passes"]
                    or {s["receiver"] for s in seals}
                    != {0, 19, a, *info["neighbors"][a]}
                    or len({s["active_sha256"] for s in seals}) != 1
                ):
                    raise ValueError("bad delivery")
                if call(arm) != calls[key]:
                    raise ValueError("forecast mismatch")
                arms[label] = arm
            yield key, calls[key]["forecast"], arms


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
