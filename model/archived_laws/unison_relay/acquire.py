"""Complete settlements to consent, opposite service and six sealed receipts."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from ..unison_reply import packet, records
from ..unison_reply.cut_clock import run
from . import law

HERE = Path(__file__).parent
DATA = HERE / "delivered.npz"
BOOK = HERE / "receipts.json"
WAIT = 8


def eligible(seed):
    """Choose only by two off-cut input errors and a final offer difference."""
    raw = np.random.default_rng(seed)
    raw.integers(7, size=20)
    raw.permutation(20)
    for _ in range(WAIT):
        raw.normal(size=(2, 30))
        raw.normal(size=(12, 4))
        close = raw.normal(size=30) * np.sqrt(3)
    offers = raw.normal(size=(2, 30))
    return max(close[0], close[26]) < -1 and offers[0, 26] > offers[1, 26]


def cases():
    seed = 2024001
    for row in range(64):
        while not eligible(seed):
            seed += 1
        for s in (-1, 1):
            for which in ("reply", "relay"):
                yield f"{which}-{seed}-{s + 1}", which, seed, s, 1 + 2 * (row % 2)
        seed += 1
    for seed in range(2025001, 2025013):
        for which in ("reply", "relay"):
            yield f"{which}-{seed}-1", which, seed, 0, 0


def relay(base, seed, setting):
    opts = {}
    if setting:
        inputs = run.Inputs(setting, None, None)
        opts = dict(source=inputs.start, phase=(1, setting[-1] * np.pi / 2))
    sample = law.settle(0, seed, base, **opts)
    late = law.simulate(0, seed, late=True, **opts)
    full = packet.full_digest(sample)
    if sample[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("different legal settlement")
    if setting and (
        inputs.opens != [list(range(1, sample[0]["passes"] + 1))] * 2
        or len(inputs.masks) != 2
        or inputs.masks[0] != inputs.masks[1]
    ):
        raise ValueError("input stream disagreement")
    law.audit(*sample)
    info, tape, hand, first = law.deliver(*sample, 0)
    seals = [first]
    for home in run.HOMES[1:]:
        i, t, h, end = law.deliver(*sample, home)
        if (
            info != i
            or "seed" in info
            or first["active_sha256"] != end["active_sha256"]
        ):
            raise ValueError("delivery disagreement")
        np.testing.assert_array_equal(hand, h, strict=True)
        for k, v in tape.items():
            np.testing.assert_array_equal(v, t[k], strict=True)
        seals.append(end)
    meta = dict(
        law=law.LAW,
        full=full,
        writes=info["passes"],
        strict=info["strict_repairs"],
        seals=seals,
    )
    return meta, dict(
        info=np.array(json.dumps(info, sort_keys=True)), hand=hand, **tape
    )


def one(job):
    base, (key, which, seed, s, j) = job
    setting = ("quiet", WAIT, s, 0, j) if s else None
    # The existing input fixture reads its seed from this module-level setting.
    with patch.object(run, "SEED", seed):
        if which == "relay":
            row, arr = relay(base, seed, setting)
        elif setting:
            row, arr = run.execute(base, setting)
        else:
            row, arr = packet.settle(base, seed, extra=run.HOMES[2:])
    return key, dict(polarity=s, phase=j, **row), arr


def pins():
    return dict(
        reference=run.pins(),
        code={f: packet.digest(HERE / f) for f in ("PLAN.md", "acquire.py", "law.py")},
    )


def capture(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, arr in pool.map(one, [(base, x) for x in cases()]):
            rows[key] = row
            arrays.update({key + "_" + name: a for name, a in arr.items()})
            if len(rows) % 40 == 0:
                print(len(rows), "settled", flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        x[0] for x in cases()
    ]:
        raise ValueError("different execution or inventory")
    with np.load(DATA, allow_pickle=False) as f:
        for key, which, seed, s, j in cases():
            row = rows[key]
            i, t, h = packet.unpack(f, key)
            if (
                row["law"] != "unison_" + which
                or row["writes"] != len(h)
                or (row["phase"], row["polarity"]) != (j, s)
                or [x["receiver"] for x in row["seals"]] != run.HOMES
                or len({x["active_sha256"] for x in row["seals"]}) != 1
            ):
                raise ValueError("bad delivery")
            records.verify(i, t, h)
            yield which, seed, s, j, (i, t, h)


if __name__ == "__main__":
    capture(Path(sys.argv[1]))
