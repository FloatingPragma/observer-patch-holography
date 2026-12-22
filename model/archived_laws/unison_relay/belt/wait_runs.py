"""Delayed response. Condition the offers until 260, then let the sphere settle."""

from concurrent.futures import ProcessPoolExecutor
from . import runs
import json
from pathlib import Path
import sys
import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock


SEED, END, HERE = runs.SEED, 260, runs.HERE
BOOK, DATA = HERE / "wait_receipts.json", HERE / "wait.npz"


def cases():
    for case in runs.cases():
        key, n, q, s, g, mode, flip, j, step = case
        if n == 0 and g == 33 and not flip:
            yield key.replace("33", "257"), n, q, s, 257, mode, flip, j, step


class Opening(runs.Opening):
    def normal(self, *, size):
        if size != (2, 30) or self.turn < runs.END or self.turn >= END:
            return super().normal(size=size)
        self.turn += 1
        x = self.rng.normal(size=size)

        def favor(e, site, yes):
            a, b = runs.PAIRS[e]
            if site not in (a, b):
                raise ValueError("missing edge")
            if (x[0, e] > x[1, e]) != ((a == site) == yes):
                x[:, e] = x[::-1, e].copy()

        for e in runs.base.INCIDENT[self.sink]:
            favor(e, self.sink, False)
        if self.turn <= self.g:
            for e in runs.base.INCIDENT[self.t]:
                move = self.turn == self.g and (
                    (e == self.a and self.mode != "B")
                    or (e == self.b and self.mode != "A")
                )
                favor(e, self.t, not move)
        if self.turn >= self.g:
            for home in self.targets:
                for e in runs.base.INCIDENT[home]:
                    if self.turn == self.g and self.t in runs.PAIRS[e]:
                        continue
                    favor(e, home, True)
        return x


def execute(job):
    folder, case = job
    key, n, q, s, g, mode, flip, j, _ = case

    def draw(seed):
        if seed == SEED:
            return Opening(n, q, s, g, mode, flip)
        if seed == [SEED, 638]:
            return runs.Detector(n, q, g, None)
        raise ValueError("stream")

    a = law.settle(0, SEED, folder, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal replay")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    if len(h) <= END or h[g - 1, 11] == 0 or "seed" in i:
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
        base=runs.pins(),
        receipts=packet.digest(runs.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "WAIT_PLAN.md"),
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
