"""Select a reversible departure and run both settings through Spindle consent."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from .....unison import versions
from .....unison_loom import reader
from ....regular_ball import drive
from ....seal_survey import larger
from ... import settle
from ..listen import booking

HERE = Path(__file__).parent
SEED = 202612191815


def choose(layout, signs):
    """Outside neighbours stay single for either location, through the next visit."""
    m = reader.layout(layout)
    slot = np.empty((m.n, 3), dtype=int)
    for i in range(2):
        slot[m.pair[:, i], m.slot[:, i]] = np.arange(len(m.pair))
    loads = np.array(layout["initial_loads"], int)
    words = [drive.compare(m, loads, row)[0] for row in signs[:9]]
    for k in range(1, 8):
        for e, ((a, b), (i, j)) in enumerate(zip(m.pair, m.slot)):
            x, y = divmod(int(words[k][a, i]) // 9, 3)
            if (x + y) % 2 == 0 or signs[k + 1, e] != x - y:
                continue
            q = x + y - 2

            def holds(h, r):
                for off in (1, 2):
                    dt, v = divmod(int(r) + off, 3)
                    edge = slot[h, v]
                    if words[k + dt][h, v] // 9 % 3 != 1:
                        return False
                    if signs[k + dt, edge] * (1 if m.pair[edge, 0] == h else -1) != q:
                        return False
                return True

            if holds(a, i) and holds(b, j):
                return dict(
                    label=k + 1,
                    edge=e,
                    start=int(a if x != 1 else b),
                    other=int(b if x != 1 else a),
                    sign=q,
                    stay=x - y,
                )
    raise ValueError("no matching pair")


def select(info, tape):
    layout = {k: info[k] for k in drive.LAYOUT}
    order = np.sign(tape["lo"] - tape["hi"]).astype(np.int8)
    p = choose(layout, order)
    loc = p["label"] - 1, p["edge"]
    order[loc] *= -1
    if choose(layout, order) != p:
        raise ValueError("selection discloses the answer")
    return p


class Stream:
    """Keep all draws in place except the specified exchange and fresh readout."""

    def __init__(self, source, instrument, pick, switch):
        self.source = source
        self.detector = instrument
        self.pick, self.switch = pick, switch
        self.n = [0, 0, 0]

    def __getattr__(self, name):
        return getattr(self.source, name)

    def normal(self, *, size):
        raw = self.source.normal(size=size)
        i = [(2, 1920), (642, 4), 1920].index(size)
        self.n[i] += 1
        if i != 0:
            return self.detector.normal(size=size)
        if self.switch and self.n[0] == self.pick["label"]:
            e = self.pick["edge"]
            raw[:, e] = raw[::-1, e].copy()
        return raw


def one(args):
    root, path, key, pick, switch = args
    seed = int(key.split("-")[1])
    rng = np.random.default_rng
    stream = Stream(rng(seed), rng([SEED, seed, switch]), pick, switch)

    def get(tag):
        return stream if tag == seed else rng(tag)

    with patch.object(np.random, "default_rng", get):
        log, tape, book = settle.law.settle(3, seed, root)
    if stream.n != [log["passes"]] * 3 or log["schedules_checked"] != 2:
        raise ValueError("incomplete run")
    versions.audit(log, tape, book)
    tag = f"{key}-{switch}"
    folder = path / tag
    folder.mkdir()
    (folder / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(folder / "pass.npz", **tape)
    np.savez_compressed(folder / "versions.npz", **book)
    print(tag, log["passes"], flush=True)
    return tag, dict(
        writes=log["passes"],
        files={f: booking.digest(folder / f) for f in booking.FILES},
    )


def run(repo, l3, path):
    path.mkdir(parents=True, exist_ok=False)
    picks = {}
    for key in larger.KEYS:
        info, tape, *_ = larger.read(l3, "spindle", key)
        picks[key] = select(info, tape)
        print(key, picks[key], flush=True)
    meta = dict(
        kernel=booking.KERNEL,
        sha256=settle.replies.KERNEL_HASH,
        seed=SEED,
        picks=picks,
        plan=booking.digest(HERE / "PLAN.md"),
        numpy=np.__version__,
    )
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        source = subprocess.check_output(
            [
                "git",
                "-C",
                repo,
                "show",
                booking.KERNEL + ":" + settle.replies.KERNEL_FILE,
            ]
        )
        if sha256(source).hexdigest() != meta["sha256"]:
            raise ValueError("wrong kernel")
        file = root / settle.replies.KERNEL_FILE
        file.parent.mkdir(parents=True)
        file.write_bytes(source)
        (root / "package.json").write_text('{"type":"module"}')
        jobs = [(root, path, k, p, i) for k, p in picks.items() for i in (0, 1)]
        with ProcessPoolExecutor(max_workers=3) as pool:
            meta["arms"] = dict(pool.map(one, jobs))
    (path / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
