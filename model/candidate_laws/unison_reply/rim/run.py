"""Prepare offers only. Execute the full Reply law, including its own consent."""

from itertools import product
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from .. import law, packet, prefix, records

HERE = Path(__file__).parent
BOOK = HERE / "manifest.json"
DATA = HERE / "delivered.npz"
SEED = 1990003
RECEIVERS = [0, 19, 11, 12, 15, 16]


def names(panel):
    return [panel + x + y + z for x, y, z in product("01", repeat=3)]


class Inputs:
    def __init__(self, name):
        self.name = name
        self.steps = []
        self.random = SimpleNamespace(default_rng=self.start)

    def __getattr__(self, key):
        return getattr(np, key)

    def start(self, seed):
        rng = np.random.default_rng(seed)
        if seed == [SEED, 638]:
            return rng
        if seed != SEED:
            raise ValueError("unrecognized stream")
        self.steps.append(0)
        steps = self.steps
        panel, _, y, z = self.name

        class Offers:
            def __getattr__(self, key):
                return getattr(rng, key)

            def normal(self, *, size):
                raw = rng.normal(size=size)
                if size == (2, 30):
                    steps[-1] += 1
                    if steps[-1] == 3:
                        if y == "1":
                            raw[:, 5] = raw[::-1, 5].copy()
                        if z == "1":
                            if raw[0, 15] >= raw[1, 15]:
                                raise ValueError("changed side")
                            avg = raw[:, 15].mean()
                            shift = -5 * np.pi / (4 * np.sqrt(2))
                            raw[:, 15] = (avg + shift, avg - shift)
                    if steps[-1] == 4 and panel == "b":
                        raw[:, 20] = raw[::-1, 20].copy()
                elif size not in (30, (12, 4)):
                    raise ValueError("unknown instrument")
                return raw

        return Offers()


def pins():
    return dict(
        **packet.pin(),
        seed=SEED,
        receivers=RECEIVERS,
        plan=packet.digest(HERE / "PLAN.md"),
        driver=packet.digest(Path(__file__)),
        service=packet.digest(packet.HERE / "packet.py"),
        previous=packet.digest(prefix.BOOK),
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for panel in "ab":
            for name in names(panel):
                inp = Inputs(name)
                swap = prefix.MASK["9" if name[1] == "1" else "both"]
                with patch.object(law, "np", inp):
                    meta, arr = packet.settle(
                        base,
                        SEED,
                        phase=(10, np.pi),
                        exchange=swap,
                        extra=RECEIVERS[2:],
                    )
                if inp.steps != [meta["writes"]] * 2:
                    raise ValueError("missing pass")
                rows[name] = meta
                arrays.update({name + "_" + k: v for k, v in arr.items()})
                print(name, meta["writes"], flush=True)
            if min(r["writes"] for r in rows.values()) >= 5:
                break
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    book = json.loads(BOOK.read_bytes())
    rows = book.pop("cases")
    if book != dict(**pins(), file=packet.digest(DATA)):
        raise ValueError("changed run")
    expected = names("a")
    if min(rows[k]["writes"] for k in expected) < 5:
        expected += names("b")
    if sorted(rows) != expected:
        raise ValueError("wrong panels")
    data = {}
    with np.load(DATA, allow_pickle=False) as f:
        for name in expected:
            arm = packet.unpack(f, name)
            info, t, h = arm
            r = rows[name]
            if (
                r["writes"] != info["passes"]
                or r["law"] != law.LAW
                or [s["receiver"] for s in r["seals"]] != RECEIVERS
                or len({s["active_sha256"] for s in r["seals"]}) != 1
            ):
                raise ValueError("bad settlement")
            records.verify(info, t, h)
            data[name] = arm
    old = prefix.load()
    for name, k in (("a000", "both"), ("a100", "9")):
        (i, t, h), (io, to, ho) = data[name], old[k]
        if i != io:
            raise ValueError("old journal")
        for field in t:
            np.testing.assert_array_equal(t[field], to[field], strict=True)
        np.testing.assert_array_equal(h, ho, strict=True)
    return data


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
