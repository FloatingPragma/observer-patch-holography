"""Enumerate the measured branches. No restart from a partially updated sphere."""

from base64 import b64encode, b64decode
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import gzip
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ..reader import arrangements, layers, sphere
from ..seat_joint import run
from ..seat_stress import innovation, matched
from ..seat_stress.forecast import circuits

HERE = Path(__file__).parent
ARCHIVE = HERE / "deliveries.json.gz"
s = run.s
ANCHORS = (105, 107)
MASKS = (0, 1, 2, 3, 5, 6)
CHECK = 24


@contextmanager
def offers(m, swap, fresh):
    used = []
    stream = np.random.default_rng([run.SEED, 191, m, fresh])

    class Draws(np.random.Generator):
        label = 0

        def normal(self, *, size):
            if size == (2, 480):
                self.label += 1
            elif size not in ((162, 4), 480):
                raise ValueError("draw shape")
            if fresh and self.label >= 4:
                return stream.normal(size=size)
            raw = super().normal(size=size)
            if size == (2, 480) and self.label in (3, 4):
                cols = (
                    [e for i, e in enumerate([168, 308, 310]) if m >> i & 1]
                    if self.label == 3
                    else list(swap)
                )
                raw[:, cols] = raw[::-1, cols].copy()
            return raw

    def start(seed):
        if seed != run.SEED or used:
            raise ValueError("start")
        run.old.feedback.shuttle.np = np
        used.append(Draws(np.random.default_rng(seed).bit_generator))
        return used[0]

    with patch.object(
        run.old.feedback.shuttle,
        "np",
        SimpleNamespace(random=SimpleNamespace(default_rng=start)),
    ):
        yield
    if len(used) != 1 or used[0].label < 4:
        raise ValueError("short run")


def execute(key, kernel=None):
    with offers(*key):
        if kernel is None:
            return s.law.simulate(2, run.SEED, late=True)
        return s.law.settle(2, run.SEED, kernel)


def data(h, t):
    mesh, left, right, a, b, x = arrangements(h, t["lab"])
    code = sphere._codes(h).reshape(mesh.n, -1, 3).transpose(1, 0, 2)
    words = 27 * a + 9 * b + 3 * x + (a + b - x)
    order = list(map(int, np.concatenate(layers(mesh, left[3], right[3]))))
    prefix = sha256()
    for arr in [
        code[:3],
        t["lab"][:4],
        *(t[k][:3] for k in ("lo", "hi", "close", "rate")),
    ]:
        prefix.update(arr.tobytes())
    return mesh, code, words, order, prefix.hexdigest()


def expand(h, homes):
    return set(homes).union(*(h["neighbors"][v] for v in homes))


def area(h, mesh, order, anchor):
    star = expand(h, {anchor})
    seen = [int(e) for e in order if not star.isdisjoint(mesh.pair[e])]
    need = star.copy()
    prior = []
    for e in reversed(order):
        if not need.isdisjoint(mesh.pair[e]):
            prior.append(e)
            need.update(mesh.pair[e])
    return dict(
        prior=prior[::-1], seen=seen, own=[e for e in seen if anchor in mesh.pair[e]]
    )


def outlines():
    out = {}
    for m, (h, t, _) in enumerate(matched.deliveries()):
        mesh, code, w, order, prefix = data(h, t)
        # Equal-word repetitions differ in hand preparation, not in load observations.
        base = {4: 0, 7: 3}.get(m, m)
        key = sha256(
            code.tobytes() + t["lab"].tobytes() + t["close"].tobytes()
        ).hexdigest()
        if m != base:
            if key != out[base]["fixed"]:
                raise ValueError("equal words disagree")
            continue
        out[m] = dict(
            fixed=key,
            word=int(w[2, 310]),
            prefix=prefix,
            regions={i: area(h, mesh, order, i) for i in ANCHORS},
            order=order,
            initial=(code[2, :, -1] // 3 % 3).tolist(),
            wins=(t["lo"][3] > t["hi"][3]).astype(int).tolist(),
            h=h,
            mesh=mesh,
            code=code[:3],
            lab=t["lab"][:4],
        )
    return out


def packet(sample, key):
    seals = s.run.check_copies(*sample)
    for v in ANCHORS:
        h, t, _, z = s.law.deliver(*sample, v)
        if "seed" in h or seals[0]["active_sha256"] != z["active_sha256"]:
            raise ValueError("different delivery")
        seals.append(z)
    mesh, _, w, order, prefix = data(h, t)
    _, c = circuits(mesh)
    edges = sorted(set.union(*(set(area(h, mesh, order, v)["seen"]) for v in ANCHORS)))
    obs = innovation.meter(
        c, (t["lo"][3:4] + t["hi"][3:4]) / 2, t["close"][3], t["rate"][3:4]
    )[0]
    if np.any(t["lo"][3] == t["hi"][3]):
        raise ValueError("tie")
    return dict(
        setting=key,
        full=run.old.feedback.full_digest(sample),
        prefix=prefix,
        writes=h["passes"],
        strict=h["strict_repairs"],
        active=seals[0]["active_sha256"],
        local=[r["local_sha256"] for r in seals],
        words=b64encode(w[3].astype("u1").tobytes()).decode(),
        winners=b64encode(np.packbits(t["lo"][3] > t["hi"][3])).decode(),
        edges=edges,
        meter=obs[edges].tolist(),
    )


def one(job):
    kernel, key = job
    sample = execute(key, kernel)
    s.check_replay(sample, execute(key))
    return packet(sample, key)


def name(row):
    m, swap, fresh = row["setting"]
    return m, tuple(swap), fresh


def odds(row, prior):
    w = b64decode(row["words"])
    return [e for e in prior if (w[e] // 27 + w[e] // 9 % 3) % 2]


def branches(book, rows, m, v):
    """Every alternative first diverges at one of the observed odd contacts."""
    prior = book[m]["regions"][v]["prior"]
    pending = [(m, (), 0)]
    while pending:
        key = pending.pop()
        yield key
        if key in rows:
            chosen = key[1]
            decisions = odds(rows[key], prior)
            first = decisions.index(chosen[-1]) + 1 if chosen else 0
            pending.extend((m, (*chosen, e), 0) for e in decisions[first:])


def tasks(book, rows):
    keys = {(m, (), i) for m in MASKS for i in range(1, CHECK + 1)}
    for m in MASKS:
        for v in ANCHORS:
            keys.update(branches(book, rows, m, v))
    return keys


def pin():
    source = run.pin()
    return {k: source[k] for k in ["source", "kernel", "collider", "numpy"]} | dict(
        plan=s.digest(HERE / "PLAN.md"), baseline=s.digest(run.VIEW / "manifest.json")
    )


def generate(repo, cache, output):
    r = s.repeat.run
    code = check_output(
        ["git", "-C", repo, "show", r.booking.KERNEL + ":" + r.KERNEL_FILE]
    )
    if sha256(code).hexdigest() != r.KERNEL_HASH:
        raise ValueError("Collider")
    book = outlines()
    rows = {}
    identity = pin()
    if cache.exists():
        with cache.open() as f:
            if json.loads(next(f)) != identity:
                raise ValueError("different run")
            for line in f:
                row = json.loads(line)
                rows[name(row)] = row
    else:
        cache.write_text(json.dumps(identity) + "\n")
    with (
        TemporaryDirectory() as tmp,
        cache.open("a") as f,
        ProcessPoolExecutor(max_workers=4) as pool,
    ):
        root = Path(tmp)
        (root / r.KERNEL_FILE).parent.mkdir(parents=True)
        (root / r.KERNEL_FILE).write_bytes(code)
        (root / "package.json").write_text('{"type":"module"}')
        while True:
            todo = sorted(
                tasks(book, rows) - rows.keys(), key=lambda k: (k[2], k[0], k[1])
            )
            print(len(rows), "done,", len(todo), "next", flush=True)
            if not todo:
                break
            for row in pool.map(one, [(root, key) for key in todo]):
                rows[name(row)] = row
                print(json.dumps(row, separators=(",", ":")), file=f, flush=True)
    if rows.keys() != tasks(book, rows):
        raise ValueError("extra entries")
    raw = json.dumps(
        dict(pin=identity, rows=[rows[k] for k in sorted(rows)]),
        separators=(",", ":"),
        allow_nan=False,
    ).encode()
    output.write_bytes(gzip.compress(raw, mtime=0))
    print(s.digest(output))


if __name__ == "__main__":
    generate(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))
