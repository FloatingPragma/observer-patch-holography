"""Release at the first opportunity after write four. Keep the paired draws."""

from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records, front
from .. import fresh, law
from . import acquire, clock, flux, flux_runs

HERE = acquire.HERE
DATA = HERE / "release.npz"
BOOK = HERE / "release_receipts.json"


class Release(flux_runs.Trial):
    def normal(self, *, size):
        if self.n >= 4 and size == (2, 30):
            # Start the same continued independent stream, retaining both
            # unsorted inputs on every subsequent comparison.
            self.fresh = self.continuation
            return fresh.Inputs.normal(self, size=size)
        return super().normal(size=size)


def pins():
    return dict(
        parent=packet.digest(flux_runs.BOOK),
        inputs=flux_runs.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "RELEASE.md"),
    )


def execute(base, index):
    def draw(seed):
        if seed == fresh.SEED:
            return Release(1, index)
        if seed == [fresh.SEED, 638]:
            return Release(0, index)
        raise ValueError("unknown input")

    a = law.settle(0, fresh.SEED, base, source=draw)
    b = law.simulate(0, fresh.SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("changed services")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for site in range(1, 20):
        info, tape, hand, last = law.deliver(*a, site)
        if (
            i != info
            or "seed" in info
            or first["active_sha256"] != last["active_sha256"]
        ):
            raise ValueError("different deliveries")
        np.testing.assert_array_equal(h, hand, strict=True)
        for name, v in t.items():
            np.testing.assert_array_equal(v, tape[name], strict=True)
        seals.append(last)
    return dict(full=full, writes=len(h), seals=seals), dict(
        info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for index in range(flux_runs.COUNT):
            key = str(index)
            rows[key], data = execute(base, index)
            arrays.update({key + "_" + name: x for name, x in data.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(str, range(flux_runs.COUNT))
    ):
        raise ValueError("wrong cases")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            seals = row["seals"]
            if (
                row["writes"] != len(h)
                or [s["receiver"] for s in seals] != list(range(20))
                or any(
                    s["active_sha256"] != seals[0]["active_sha256"]
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for s in seals
                )
            ):
                raise ValueError("missing seal")
            records.verify(i, t, h)
            if clock.commitment(i, t, h) != seals[0]["active_sha256"]:
                raise ValueError("missing commitment")
            yield key, (i, t, h)


def count(data, first):
    signs = []
    observed = []
    ideal = []
    locations = []
    duration = []
    for i, t, h in data.values():
        meter = flux.addresses(i)[0]
        hits = t["close"][[first, -1]] @ meter
        observed.append(np.where(hits < -1.5, 1, -1))
        loads = front._words(i)[[first, -1], 13, -1] // 3 % 3
        ideal.append(np.where(loads == 0, 1, -1))
        signs.append(h[2, 5])
        (address,) = np.flatnonzero(np.asarray(i["final_loads"]) == 0)
        locations.append(str(address))
        duration.append(len(h) - first)
    truth = np.array(signs)[:, None]
    return dict(
        meter=np.sum(observed == truth, axis=0).tolist(),
        charge=np.sum(ideal == truth, axis=0).tolist(),
        vacancy_by_sign={
            str(s): dict(
                Counter(x for x, y in zip(locations, signs, strict=True) if y == s)
            )
            for s in (1, -1)
        },
        free_writes=duration,
    )


def report():
    held = dict(flux_runs.load())
    immediate = dict(load())
    for name, (i, t, h) in immediate.items():
        b, u, v = held[name]
        np.testing.assert_array_equal(h[:4], v[:4])
        np.testing.assert_array_equal(front._words(i)[:4], front._words(b)[:4])
        for k in t:
            np.testing.assert_array_equal(t[k][:4], u[k][:4])
        np.testing.assert_array_equal(
            np.sort([t["lo"][4], t["hi"][4]], axis=0),
            np.sort([u["lo"][4], u["hi"][4]], axis=0),
        )
    return dict(
        receipt=packet.digest(BOOK),
        n=len(held),
        immediate=count(immediate, 4),
        held=count(held, 64),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1, allow_nan=False))
