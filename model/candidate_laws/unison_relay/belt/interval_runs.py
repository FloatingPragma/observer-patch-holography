"""Two-way coded pulses on independent draws."""

from concurrent.futures import ProcessPoolExecutor
from . import runs, mail_runs
import json
from pathlib import Path
import sys
import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock


SEED, HERE = runs.SEED, runs.HERE
BOOK, DATA = HERE / "interval_receipts.json", HERE / "interval.npz"


END = 164


def cases():
    for n in range(115, 163):
        yield str(n), n, (n - 67) % 3 - 1


def program(n):
    rng = runs.stream(n, 2)
    phases = rng.integers(-1, 2, size=2)
    intervals = 2 * rng.integers(2, size=2) - 1
    return tuple((int(p), int(p + b)) for p, b in zip(phases, intervals, strict=True))


class Opening(mail_runs.Opening):
    def __init__(self, n, q):
        super().__init__(n, q)
        for e, offsets in zip((0, 9), program(n), strict=True):
            self.pulses[e] = {
                g + b + 4 * k
                for g, b in zip((5, 101), offsets, strict=True)
                for k in range(4)
            }


def execute(job):
    folder, case = job
    key, n, q = case

    def draw(seed):
        if seed == SEED:
            return Opening(n, q)
        if seed == [SEED, 638]:
            return runs.stream(n, 0)
        raise ValueError("stream")

    a = law.settle(0, SEED, folder, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal replay")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    if len(h) <= END or "seed" in i:
        raise ValueError("invalid release")
    seals = [first]
    for who in range(1, 20):
        info, tape, hand, seal = law.deliver(*a, who)
        if info != i or seal["active_sha256"] != first["active_sha256"]:
            raise ValueError("record mismatch")
        for name in t:
            np.testing.assert_array_equal(t[name], tape[name], strict=True)
        np.testing.assert_array_equal(h, hand, strict=True)
        seals.append(seal)
    return (
        key,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        base=mail_runs.pins(),
        reader=packet.digest(HERE / "mail.py"),
        receipts=packet.digest(runs.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "INTERVAL_PLAN.md"),
    )


def generate(repo):
    rows, arrays = {}, {}
    tag = pins()
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for name, row, arm in pool.map(execute, [(folder, c) for c in cases()]):
            rows[name] = row
            arrays.update({name + "_" + k: v for k, v in arm.items()})
            if len(rows) % 50 == 0:
                print(len(rows), flush=True)
    if pins() != tag:
        raise ValueError("changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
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
