"""Exercise both sides of one comparison without setting the detector answer."""

from pathlib import Path
import sys
import json
from unittest.mock import patch

import numpy as np

from .. import packet, law, prefix, records
from . import run

BOOK = run.HERE / "branch_receipts.json"
DATA = run.HERE / "branches.npz"
VALUES = {"l": 0.001, "h": 0.999}


def address(hand):
    masks = [np.flatnonzero(row).tolist() for row in hand[:3]]
    return [len(mask) for mask in masks], masks[2].index(12)


class Inputs(run.Inputs):
    def __init__(self, name, hand, value):
        super().__init__(name)
        self.sizes, self.slot = address(hand)
        self.value = value
        self.streams = []

    def start(self, seed):
        rng = super().start(seed)
        if seed != [run.SEED, 638]:
            return rng
        self.streams.append([])
        counts = self.streams[-1]
        owner = self

        class Hand:
            def random(self, size):
                counts.append(size)
                v = rng.random(size)
                if len(counts) == 3:
                    if counts != owner.sizes:
                        raise ValueError("activation changed")
                    v[owner.slot] = owner.value
                return v

        return Hand()


def pins():
    return dict(
        **run.pins(),
        source=packet.digest(run.BOOK),
        draws=VALUES,
        branch=packet.digest(Path(__file__)),
        design=packet.digest(run.HERE / "BRANCH.md"),
    )


def generate(repo):
    rows, arrays = {}, {}
    original = run.load()
    with packet.collider(repo) as base:
        for name, (_, _, h) in original.items():
            for label, value in VALUES.items():
                key = name + label
                draws = Inputs(name, h, value)
                swap = prefix.MASK["9" if name[1] == "1" else "both"]
                with patch.object(law, "np", draws):
                    meta, arr = packet.settle(
                        base,
                        run.SEED,
                        phase=(10, np.pi),
                        exchange=swap,
                        extra=run.RECEIVERS[2:],
                    )
                if (
                    draws.steps != [meta["writes"]] * 2
                    or len(draws.streams) != 2
                    or draws.streams[0] != draws.streams[1]
                    or address(arr["hand"]) != address(h)
                ):
                    raise ValueError("draw address or replay")
                rows[key] = meta
                arrays.update({key + "_" + k: v for k, v in arr.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    original = run.load()
    book = json.loads(BOOK.read_bytes())
    cases = book.pop("cases")
    expected = {k + label for k in original for label in VALUES}
    if book != dict(**pins(), file=packet.digest(DATA)) or set(cases) != expected:
        raise ValueError("changed run")
    data = {}
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in cases.items():
            i, t, h = packet.unpack(f, key)
            if (
                i["passes"] != row["writes"]
                or row["law"] != law.LAW
                or [r["receiver"] for r in row["seals"]] != run.RECEIVERS
                or len({r["active_sha256"] for r in row["seals"]}) != 1
            ):
                raise ValueError("delivery")
            records.verify(i, t, h)
            io, to, ho = original[key[:-1]]
            if address(h) != address(ho) or not np.array_equal(h[:3] != 0, ho[:3] != 0):
                raise ValueError("different masks")
            if h[2, 12] == ho[2, 12]:
                if io != i:
                    raise ValueError("history changed at unchanged answer")
                for col in t:
                    np.testing.assert_array_equal(t[col], to[col], strict=True)
                np.testing.assert_array_equal(h, ho, strict=True)
            data[key] = i, t, h
    return data


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
