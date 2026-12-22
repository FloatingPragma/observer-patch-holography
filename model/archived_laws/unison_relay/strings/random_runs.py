"""Unconditioned, complete L0 Relay settlements, including zero-write openings."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock

HERE = Path(__file__).parent
BOOK, DATA = HERE / "random_receipts.json", HERE / "random.npz"
SEEDS = range(202612220, 202612316)


def pins():
    return dict(
        law=law.LAW,
        collider=packet.pin(),
        files={
            name: packet.digest(HERE / name)
            for name in (
                "HEAT_PLAN.md",
                "random_runs.py",
                "../law.py",
                "../../unison_reply/law.py",
                "../../unison_spindle/law.py",
                "../../unison_spindle/repair.mjs",
                "../../unison_loom/law.py",
                "../../unison_loom/connection.py",
                "../../unison_weave/law.py",
                "../../unison_weave/transport.py",
                "../../unison_thread/law.py",
                "../../unison/candidate.py",
                "../../unison/versions.py",
                "../../unison/observer.py",
                "../../chime/sphere.py",
                "../../chime/memory.py",
                "../../chime/ports.py",
                "../../chime/delivery.py",
            )
        },
    )


def execute(job):
    folder, seed = job
    active = law.settle(0, seed, folder)
    late = law.simulate(0, seed, late=True)
    full = packet.full_digest(active)
    if active[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("service order changed the history")
    law.audit(*active)
    info, tape, hand, first = law.deliver(*active, 0)
    if "seed" in info:
        raise ValueError("seed in delivered record")
    seals = [first]
    for receiver in range(1, 20):
        i, t, h, seal = law.deliver(*active, receiver)
        if i != info or seal["active_sha256"] != first["active_sha256"]:
            raise ValueError("different active record")
        np.testing.assert_array_equal(h, hand, strict=True)
        for name, data in tape.items():
            np.testing.assert_array_equal(t[name], data, strict=True)
        seals.append(seal)
    return (
        str(seed),
        dict(full=full, writes=len(hand), seals=seals),
        dict(info=np.array(json.dumps(info, sort_keys=True)), hand=hand, **tape),
    )


def generate(repo):
    receipt = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, arm in pool.map(execute, [(folder, seed) for seed in SEEDS]):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in arm.items()})
    if pins() != receipt:
        raise ValueError("acquisition files changed during execution")
    packet.save(BOOK, DATA, dict(**receipt, cases=rows), arrays)


def load():
    """Verify each complete active history against all twenty receiver seals."""
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(str, SEEDS)
    ):
        raise ValueError("different receipt or inventory")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            records.verify(i, t, h)
            sig = clock.commitment(i, t, h)
            if (
                i["level"] != 0
                or row["writes"] != len(h)
                or len(row["seals"]) != 20
                or any(
                    s["receiver"] != j
                    or s["active_sha256"] != sig
                    or s["first"] != 0
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for j, s in enumerate(row["seals"])
                )
            ):
                raise ValueError("unverified delivery")
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
    counts = [len(h) for _, (_, _, h) in load()]
    print(
        len(counts),
        "starts,",
        counts.count(0),
        "without a write,",
        sum(counts),
        "active writes",
    )
