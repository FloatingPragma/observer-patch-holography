"""Selected changes of detector uniforms. Every arm starts at the mirror opening."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import front, packet, records
from .. import law
from ..echo import clock
from . import mirror_runs as mirror, runs

HERE, SEED = runs.HERE, runs.SEED
BOOK, DATA = HERE / "hand_receipts.json", HERE / "hand.npz"
EPS = 2.0**-48


def movement(arm):
    info, tape, _ = arm
    return front._gains(front.field.layout(info), front._words(info), tape["lab"])


def breach(a, b):
    n = min(len(a), len(b))
    diff = np.flatnonzero(np.any(a[:n] + b[:n], axis=1))
    if diff.size:
        return int(diff[0]) + 1
    return None if len(a) == len(b) else n + 1


def selected():
    fresh = {
        k: a
        for case, (k, a) in zip(runs.cases(), runs.load(), strict=True)
        if case[1] > 0
    }
    for case, (key, b) in zip(mirror.cases(), mirror.load(), strict=True):
        if case[0] != key:
            raise ValueError("alignment")
        a = fresh[key]
        first = breach(movement(a), movement(b))
        if first is None:
            continue
        if not runs.END + 1 < first <= min(len(a[2]), len(b[2])):
            raise ValueError("missing matched write")
        want, old = a[2][first - 2], b[2][first - 2]
        active = np.flatnonzero(old).tolist()
        homes = np.flatnonzero(want != old).tolist()
        if not homes or not np.array_equal(want != 0, old != 0):
            raise ValueError("no paired active signs")
        for subset in [homes] + ([[h] for h in homes] if len(homes) > 1 else []):
            label = "all" if subset == homes else str(subset[0])
            intent = dict(
                pair=key,
                write=first - 1,
                active=active,
                homes=subset,
                signs=want[subset].tolist(),
            )
            yield key + "-" + label, case, intent, a, b


class Detector(runs.Detector):
    def __init__(self, n, q, g, intent):
        super().__init__(n, q, g, None)
        self.intent = intent

    def random(self, count):
        u = super().random(count)
        if self.k == self.intent["write"]:
            active = self.intent["active"]
            if len(active) != count:
                raise ValueError("wrong active count")
            for h, s in zip(self.intent["homes"], self.intent["signs"], strict=True):
                u[active.index(h)] = EPS if s == 1 else 1 - EPS
        return u


def execute(job):
    folder, name, case, intent = job
    _, n, q, s, g, mode, flip, _, _ = case

    def draw(seed):
        if seed == SEED:
            return mirror.Opening(n, q, s, g, mode, flip)
        if seed == [SEED, 638]:
            return Detector(n, q, g, intent)
        raise ValueError("stream")

    a = law.settle(0, SEED, folder, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal replay")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    if len(h) <= intent["write"] or "seed" in i:
        raise ValueError("missing test write")
    seals = [first]
    for who in range(1, 20):
        j, u, k, seal = law.deliver(*a, who)
        if i != j or first["active_sha256"] != seal["active_sha256"]:
            raise ValueError("delivery")
        np.testing.assert_array_equal(k, h, strict=True)
        for channel in t:
            np.testing.assert_array_equal(u[channel], t[channel], strict=True)
        seals.append(seal)
    return (
        name,
        dict(intent=intent, full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        base=mirror.pins(),
        mirror=packet.digest(mirror.BOOK),
        files={k: packet.digest(HERE / k) for k in ("HAND_PLAN.md", "hand_runs.py")},
    )


def generate(repo):
    tag = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=5) as pool:
        jobs = [(folder, name, c, intent) for name, c, intent, _, _ in selected()]
        for name, row, arm in pool.map(execute, jobs):
            rows[name] = row
            arrays.update({name + "_" + k: v for k, v in arm.items()})
    if tag != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(row["writes"] for row in rows.values()), "writes")


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)):
        raise ValueError("receipt")
    with np.load(DATA, allow_pickle=False) as f:
        for (name, row), (key, _, intent, a, b) in zip(
            rows.items(), selected(), strict=True
        ):
            if key != name or row["intent"] != intent:
                raise ValueError("wrong intervention")
            i, t, h = packet.unpack(f, name)
            sig = clock.commitment(i, t, h)
            if (
                row["writes"] != len(h)
                or len(row["seals"]) != 20
                or any(
                    s["receiver"] != j
                    or s["active_sha256"] != sig
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for j, s in enumerate(row["seals"])
                )
            ):
                raise ValueError("seals")
            records.verify(i, t, h)
            yield name, intent, a, b, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
