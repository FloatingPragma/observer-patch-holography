"""An endpoint acts on its own previous commitment. All intermediate draws are free."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np
from ...unison_reply import packet
from .. import law
from ..watch import runs as archive, round_runs as prior

SEED = 202612209
N = 64
HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "local.npz"


def cases():
    for p, n, a, b in product(("fixed", "random"), range(N), (0, 1), (0, 1)):
        yield f"{p}-{n}-{a}-{b}", p, n, a, b


class Inputs:
    def __init__(self, p, n, a, b):
        self.rng = np.random.default_rng([SEED, n, 1])
        self.p, self.a, self.b = p, a, b
        self.turn = 0
        self.reply = False
        self.received = None

    def integers(self, top, *, size):
        return prior.Inputs(0, 0).integers(top, size=size)

    def permutation(self, n):
        x = self.rng.permutation(n)
        return x if self.p == "random" else prior.Inputs(0, 0).permutation(n)

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size != (2, 30):
            return x
        self.turn += 1
        if self.turn > 3:
            return x
        if self.turn == 3:
            if self.received is None:
                raise ValueError("missing local word")
            self.reply = bool(self.b and self.received // 3 % 3 == 0)
        for home, other, release in (
            (1, 0, self.turn == 2 and self.a),
            (12, 11, self.reply),
        ):
            for k, pair in enumerate(prior.PAIRS):
                if home in pair:
                    x[pair.index(home), k] = (
                        12.0 if release and other in pair else -12.0
                    )
        return x

    def stream(self, n):
        def source(seed):
            if seed == SEED:
                return self
            if seed == [SEED, 638]:
                return np.random.default_rng([SEED, n, 0])
            raise ValueError("stream")

        return source


def execute(job):
    folder, (key, p, n, a, b) = job
    lab = Inputs(p, n, a, b)
    live = []
    repair = law.Relay.repair

    def observe(writer, codes, *args, **kwargs):
        completed = repair(writer, codes, *args, **kwargs)
        k = len(writer.snapshots) - 1
        if k != lab.turn:
            raise ValueError("not one write per opening")
        if k <= 3:
            for home in (1, 12):
                live.append(
                    dict(
                        write=k,
                        home=home,
                        code=int(codes[home, -1]),
                        root=writer.snapshots[k][home].tobytes().hex(),
                    )
                )
        if k == 2:
            lab.received = int(codes[12, -1])
        return completed

    # In a dedicated worker process. Replay without the live recording wrapper.
    with patch.object(law.Relay, "repair", observe):
        first = law.settle(0, SEED, folder, source=lab.stream(n))
    repeat = Inputs(p, n, a, b)
    repeat.received = lab.received
    second = law.simulate(0, SEED, late=True, source=repeat.stream(n))
    full = packet.full_digest(first)
    if (
        first[0] != second[0]
        or packet.full_digest(second) != full
        or repeat.reply != lab.reply
    ):
        raise ValueError("opposite order or recording changed the result")
    law.audit(*first)
    i, t, h, seal = law.deliver(*first, 0)
    if "seed" in i:
        raise ValueError("seed")
    seals = [seal]
    for who in range(1, 20):
        other, u, g, tag = law.deliver(*first, who)
        if other != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(h, g, strict=True)
        for k in t:
            np.testing.assert_array_equal(t[k], u[k], strict=True)
        seals.append(tag)
    return (
        key,
        dict(writes=len(h), full=full, seals=seals, live=live, reply=lab.reply),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        previous=prior.pins(),
        seed=SEED,
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "PLAN.md"),
    )


def generate(repo):
    before = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, values in pool.map(execute, ((folder, x) for x in cases())):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in values.items()})
            if len(rows) % 64 == 0:
                print(len(rows), flush=True)
    if before != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**before, cases=rows), arrays)
    print(len(rows), sum(x["writes"] for x in rows.values()))


def load():
    yield from archive.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
