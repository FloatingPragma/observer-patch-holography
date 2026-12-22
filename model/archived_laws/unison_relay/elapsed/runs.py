"""Retain every two-write return and vary just preparation and terminal probe."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from ...unison_reply import front, packet
from .. import law
from ..strings import random_runs as first, validation_runs as second
from ..watch import runs as watch

HERE = Path(__file__).parent
N = 18
BOOK, DATA = HERE / "receipts.json", HERE / "returns.npz"
HOLD, PROBES = HERE / "held_receipts.json", HERE / "held.npz"


def readmask(w):
    return (w // 27 != w // 3 % 3).any(axis=-1) & (w[..., -1] // 3 % 3 == 1)


def tags(i, t):
    """Initial owner, first close and first detector. No signs."""
    owners = list(range(20))
    mid = {}
    for k, (lab, w) in enumerate(
        zip(t["lab"][:2], front._words(i)[:2], strict=True), 1
    ):
        cursor = [0] * 20
        for a, b in front._contacts(lab):
            x, y = map(int, (w[a, cursor[a]], w[b, cursor[b]]))
            cursor[a] += 1
            cursor[b] += 1
            if (x // 27 - x // 3 % 3) + (y // 27 - y // 3 % 3) != 0:
                raise ValueError("transfer")
            if x // 27 != x // 3 % 3:
                owners[a], owners[b] = owners[b], owners[a]
        for a in np.flatnonzero(readmask(w)):
            j = owners[a]
            if j is not None:
                yield j, mid.get(j), int(a)
            owners[a] = None
        mid = {j: a for a, j in enumerate(owners) if j is not None}


def panel():
    for source in (first, second):
        for key, arm in source.load():
            i, t, _ = arm
            for a, b, c in tags(i, t):
                if a == c and b not in (None, a):
                    yield int(key), a, b, arm


def series(seed, a, j):
    for count in range(1, N + 1):
        yield f"{seed}-{a}-{j}-{count}", seed, a, j, count


def cases(origins, held):
    for seed, a, b, arm in origins:
        for j in (3,) if held else (0, 1, 2):
            yield from series(seed, a, j)


def settings(original, a):
    i, _, h = original
    m = readmask(front._words(i)[:2])
    np.testing.assert_array_equal(m, h[:2] != 0)
    if not m[1, a]:
        raise ValueError("missing detector")
    return int(m[0].sum()), int(m[1].sum()), int(m[1, :a].sum())


def same(old, new, a):
    i, t, h = old
    j, u, g = new
    for field in ("initial_loads", "faces", "neighbors", "ballots", "partners"):
        if i[field] != j[field]:
            raise ValueError("opening changed")
    np.testing.assert_array_equal(front._words(i)[:2], front._words(j)[:2])
    for name in t:
        np.testing.assert_array_equal(t[name][:2], u[name][:2], strict=True)
    mask = np.ones((2, 20), bool)
    mask[1, a] = False
    np.testing.assert_array_equal(h[:2][mask], g[:2][mask], strict=True)
    if abs(g[1, a]) != 1:
        raise ValueError("no terminal sign")


class Detector:
    def __init__(self, stream, counts, u):
        self.rng = np.random.default_rng(stream)
        self.counts = counts
        self.u = u
        self.k = 0

    def random(self, count):
        x = self.rng.random(count)
        self.k += 1
        if self.k <= 2 and self.counts[self.k - 1] != count:
            raise ValueError("wrong read count")
        if self.k == 2:
            x[self.counts[2]] = self.u
        return x


def execute(folder, original, seed, a, j, u):
    config = settings(original, a)

    def source(stream):
        if stream == seed:
            return np.random.default_rng(seed)
        if stream == [seed, 638]:
            return Detector(stream, config, u)
        raise ValueError("stream")

    opts = dict(phase=(a, j * np.pi / 2), source=source)
    raw = law.settle(0, seed, folder, **opts)
    late = law.simulate(0, seed, late=True, **opts)
    full = packet.full_digest(raw)
    if raw[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("opposite order")
    law.audit(*raw)
    i, t, h, seal = law.deliver(*raw, 0)
    if "seed" in i:
        raise ValueError("seed")
    same(original, (i, t, h), a)
    seals = [seal]
    for who in range(1, 20):
        info, meter, sign, tag = law.deliver(*raw, who)
        if info != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(sign, h, strict=True)
        for key in t:
            np.testing.assert_array_equal(meter[key], t[key], strict=True)
        seals.append(tag)
    return (
        dict(full=full, uniform=u, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def batch(job):
    folder, seed, a, arm, j = job
    low, high = 0.0, 1.0
    out = []
    for name, *_ in series(seed, a, j):
        u = (low + high) / 2
        row, tape = execute(folder, arm, seed, a, j, u)
        if tape["hand"][1, a] > 0:
            low = u
        else:
            high = u
        out.append((name, row, tape))
    return out


def pins(held):
    tag = dict(
        previous=second.pins(),
        receipt=packet.digest(second.BOOK),
        plan=packet.digest(HERE / "PLAN.md"),
        driver=packet.digest(Path(__file__)),
    )
    if held:
        tag.update(
            training=packet.digest(BOOK),
            forecast=packet.digest(HERE / "forecast.json"),
            reader=packet.digest(HERE / "inverse.py"),
        )
    return tag


def generate(repo, held):
    meta = pins(held)
    rows, arrays = {}, {}
    origins = list(panel())
    if len(origins) != 20:
        raise ValueError("unexpected inventory")
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        jobs = [
            (folder, seed, a, arm, j)
            for seed, a, b, arm in origins
            for j in ((3,) if held else (0, 1, 2))
        ]
        for group in pool.map(batch, jobs):
            for name, row, tape in group:
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in tape.items()})
            print(len(rows), flush=True)
    if meta != pins(held):
        raise ValueError("changed inputs")
    book, data = (HOLD, PROBES) if held else (BOOK, DATA)
    packet.save(book, data, dict(**meta, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def brackets(held):
    book, data = (HOLD, PROBES) if held else (BOOK, DATA)
    meta = json.loads(book.read_bytes())["cases"]
    origins = list(panel())
    base = {(seed, a): arm for seed, a, _, arm in origins}
    history = watch.deliveries(book, data, pins(held), cases(origins, held))
    result = {}
    for (name, seed, a, j, k), (key, arm) in zip(
        cases(origins, held), history, strict=True
    ):
        if k == 1:
            low, high = 0.0, 1.0
        same(base[seed, a], arm, a)
        u = (low + high) / 2
        if key != name or meta[name]["uniform"] != u:
            raise ValueError("probe input")
        if arm[2][1, a] > 0:
            low = u
        else:
            high = u
        if k == N:
            result[seed, a, j] = (low, high)
    return result


if __name__ == "__main__":
    if sys.argv[2] not in ("train", "held"):
        raise ValueError("panel")
    generate(Path(sys.argv[1]), sys.argv[2] == "held")
