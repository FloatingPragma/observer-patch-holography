"""Delayed trial 127 from opening, intervening on a single detector uniform."""

import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock
from ..exchange import remote

HERE = Path(__file__).parent
BOOK, DATA = HERE / "matched_receipts.json", HERE / "matched.npz"
TRIAL = 127
SETTINGS = {"native": None, "low": 0.01, "high": 0.99, "middle": 0.20}


def cases():
    for label, draw in SETTINGS.items():
        for s in (-1, 0, 1):
            yield f"{label}-{s + 1}", draw, s


class Detector:
    """Weave.read requests one vector per write, including empty vectors."""

    def __init__(self, rng, draw):
        self.rng, self.draw = rng, draw
        self.n = 0

    def random(self, size):
        x = self.rng.random(size)
        self.n += 1
        if self.n == 30 and self.draw is not None:
            if size != 2:
                raise ValueError("wrong read count")
            x[0] = self.draw
        return x


def source(s, draw):
    original = remote.source(TRIAL, -1, s)

    def stream(seed):
        rng = original(seed)
        return Detector(rng, draw) if seed == [remote.SEED, 638] else rng

    return stream


def execute(base, draw, s):
    inputs = source(s, draw)
    a = law.settle(0, remote.SEED, base, source=inputs)
    b = law.simulate(0, remote.SEED, late=True, source=inputs)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("service order")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    np.testing.assert_array_equal(np.flatnonzero(h[29]), [1, 6])
    seals = [first]
    for home in range(1, 20):
        info, tape, hands, seal = law.deliver(*a, home)
        if (
            info != i
            or "seed" in info
            or seal["active_sha256"] != first["active_sha256"]
        ):
            raise ValueError("different active record")
        np.testing.assert_array_equal(hands, h, strict=True)
        for channel in t:
            np.testing.assert_array_equal(tape[channel], t[channel], strict=True)
        seals.append(seal)
    return (
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        previous=remote.pins(),
        delayed_receipts=packet.digest(remote.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "MATCHED_PLAN.md"),
        detector=packet.digest(HERE / "../../unison_weave/law.py"),
    )


def generate(repo):
    rows, arrays = {}, {}
    archive = json.loads(remote.BOOK.read_bytes())["cases"]
    with packet.collider(repo) as folder:
        for key, draw, s in cases():
            row, arm = execute(folder, draw, s)
            if draw is None and row != archive[f"{TRIAL}-{s + 1}"]:
                raise ValueError("native record differs from delayed trial")
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in arm.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        v[0] for v in cases()
    ]:
        raise ValueError("receipt")
    with np.load(DATA, allow_pickle=False) as f:
        for name, row in rows.items():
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
            yield name, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
