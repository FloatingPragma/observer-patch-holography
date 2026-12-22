"""Retain every one-write return and vary just preparation and terminal probe."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from ....unison_reply import front, packet
from ... import law
from ...elapsed import circle_runs, ordinary_runs, runs as early

from ...strings import random_runs as first, validation_runs as second
from ...watch import runs as watch

HERE = Path(__file__).parent
N = 22
BOOK, DATA = HERE / "receipts.json", HERE / "returns.npz"


def inventory():
    from collections import Counter

    counts = Counter()
    found = []
    for source in (first, second, ordinary_runs, circle_runs):
        for key, (i, t, h) in source.load():
            counts["spheres"] += 1
            if not len(h):
                continue
            w = front._words(i)[0]
            mask = early.readmask(w)
            np.testing.assert_array_equal(mask, h[0] != 0)
            counts["reads"] += int(mask.sum())
            lab = t["lab"][0]
            for end in np.flatnonzero(mask):
                site = int(end)
                back = [site]
                j = 2
                while j >= 0:
                    word = w[site, j]
                    if word // 27 != word // 3 % 3:
                        peer = int(lab[site, j])
                        j = list(lab[peer]).index(site)
                        site = peer
                        back.append(site)
                    j -= 1
                if len(back) > 1 and site == end:
                    found.append([key, back[::-1]])
    if found != [["202612434", [19, 5, 15, 10, 14, 19]]]:
        raise ValueError("route census")
    return dict(**counts, found=found)


def panel():
    for key, arm in ordinary_runs.load():
        if key == "202612434":
            yield int(key), 19, 19, arm


def series(seed, a, j):
    for count in range(1, N + 1):
        yield f"{seed}-{a}-{j}-{count}", seed, a, j, count


def cases(origins):
    for seed, a, b, arm in origins:
        for j in range(4):
            yield from series(seed, a, j)


def settings(original, a):
    i, _, h = original
    m = early.readmask(front._words(i)[:1])
    np.testing.assert_array_equal(m, h[:1] != 0)
    if not m[0, a]:
        raise ValueError("missing detector")
    return int(m[0].sum()), int(m[0, :a].sum())


def same(old, new, a):
    i, t, h = old
    j, u, g = new
    for field in ("initial_loads", "faces", "neighbors", "ballots", "partners"):
        if i[field] != j[field]:
            raise ValueError("opening changed")
    np.testing.assert_array_equal(front._words(i)[:1], front._words(j)[:1])
    for name in t:
        np.testing.assert_array_equal(t[name][:1], u[name][:1], strict=True)
    mask = np.ones((1, 20), bool)
    mask[0, a] = False
    np.testing.assert_array_equal(h[:1][mask], g[:1][mask], strict=True)
    if abs(g[0, a]) != 1:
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
        if self.k <= 1 and self.counts[self.k - 1] != count:
            raise ValueError("wrong read count")
        if self.k == 1:
            x[self.counts[1]] = self.u
        return x


def execute(folder, original, seed, a, det, j, u):
    config = settings(original, det)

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
    same(original, (i, t, h), det)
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
    folder, seed, a, b, arm, j = job
    low, high = 0.0, 1.0
    out = []
    for name, *_ in series(seed, a, j):
        u = (low + high) / 2
        row, tape = execute(folder, arm, seed, a, b, j, u)
        if tape["hand"][0, b] > 0:
            low = u
        else:
            high = u
        out.append((name, row, tape))
    return out


def pins():
    return dict(
        previous=circle_runs.pins(),
        latest=packet.digest(circle_runs.BOOK),
        prior=packet.digest(ordinary_runs.BOOK),
        plan=packet.digest(HERE / "PLAN.md"),
        driver=packet.digest(Path(__file__)),
    )


def generate(repo):
    inventory()
    meta = pins()
    rows, arrays = {}, {}
    origins = list(panel())
    if len(origins) != 1:
        raise ValueError("unexpected inventory")
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        jobs = [
            (folder, seed, a, b, arm, j)
            for seed, a, b, arm in origins
            for j in (range(4))
        ]
        for group in pool.map(batch, jobs):
            for name, row, tape in group:
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in tape.items()})
            print(len(rows), flush=True)
    if meta != pins():
        raise ValueError("changed inputs")
    book, data = BOOK, DATA
    packet.save(book, data, dict(**meta, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def brackets():
    book, data = BOOK, DATA
    meta = json.loads(book.read_bytes())["cases"]
    origins = list(panel())
    base = {(seed, a): (b, arm) for seed, a, b, arm in origins}
    history = watch.deliveries(book, data, pins(), cases(origins))
    result = {}
    for (name, seed, a, j, k), (key, arm) in zip(cases(origins), history, strict=True):
        if k == 1:
            low, high = 0.0, 1.0
        b, old = base[seed, a]
        same(old, arm, b)
        u = (low + high) / 2
        if key != name or meta[name]["uniform"] != u:
            raise ValueError("probe input")
        if arm[2][0, b] > 0:
            low = u
        else:
            high = u
        if k == N:
            result[seed, a, j] = (low, high)
    return result


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
