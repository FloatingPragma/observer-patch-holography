"""Unchanged Knot on one opening, then independent draws to consent."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ...unison_reply import packet
from .. import law, runs
from ..recoil import acquire as prior

HERE = Path(__file__).parent
BOOK = HERE / "receipts.json.gz"
DATA = HERE / "deliveries.npz"
PLAN = "1390ef68a99f84e45d10cb55b135c2b1532c20500c271e20015c268149756201"
N = 128


def pins():
    if packet.digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("plan changed")
    return dict(
        plan=PLAN,
        prior=prior.pins(),
        driver=packet.digest(Path(__file__)),
        kernel_run=packet.digest(Path(packet.__file__)),
        cases_expected=N,
    )


class Opening(prior.Drive):
    """Apply the old positive drive only to the very first offers."""

    def __init__(self, k):
        super().__init__(1, 1, k)
        self.fresh = np.random.default_rng([202612642, k, 0])

    def normal(self, *, size):
        if self.count == 0:
            if size != (2, 30):
                raise ValueError("expected first offers")
            return super().normal(size=size)
        return self.fresh.normal(size=size)


def settings(k):
    def source(seed):
        if seed == runs.SEED:
            return Opening(k)
        if seed == [runs.SEED, 638]:
            return np.random.default_rng([202612642, k, 1])
        raise ValueError("unknown stream")

    return dict(source=source, instrument=lambda write, site: prior.AXIS)


def execute(job):
    folder, k = job
    actual = law.settle(0, runs.SEED, folder, **settings(k))
    other = law.simulate(0, runs.SEED, late=True, **settings(k))
    full = packet.full_digest(actual)
    if actual[0] != other[0] or full != packet.full_digest(other):
        raise ValueError(("changed under service order", k))
    law.audit(*actual)
    i, t, h, first = law.deliver(*actual, 0)
    seals = [first]
    for site in range(1, 20):
        a, b, c, s = law.deliver(*actual, site)
        if (
            a != i
            or b.keys() != t.keys()
            or any(not np.array_equal(b[name], t[name]) for name in t)
            or not np.array_equal(c, h)
            or s["active_sha256"] != first["active_sha256"]
        ):
            raise ValueError(("disagreement", k, site))
        seals.append(s)
    end = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(20)]
    meta = dict(
        info=i, full=full, seals=seals, law=actual[0]["law"], terminal=end.tolist()
    )
    runs.verify(meta, t, h)
    return str(k), meta, dict(hand=h, **t)


def generate(repo):
    header = pins()
    run = packet.run
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("Collider kernel")
    rows = {}
    parts = {}
    with TemporaryDirectory(dir=HERE) as path, ProcessPoolExecutor(max_workers=4) as pool:
        folder = Path(path)
        kernel = folder / run.KERNEL_FILE
        kernel.parent.mkdir(parents=True)
        kernel.write_bytes(code)
        (folder / "package.json").write_text('{"type":"module"}')
        for key, meta, data in pool.map(execute, [(folder, k) for k in range(N)]):
            rows[key] = meta
            for name, value in data.items():
                parts.setdefault(name, []).append(value)
    if header != pins() or len(rows) != N:
        raise ValueError("changed source or missing run")
    arrays = {k: np.concatenate(v) for k, v in parts.items()}
    if BOOK.exists() or DATA.exists():
        with np.load(DATA, allow_pickle=False) as saved:
            if set(saved.files) != set(arrays):
                raise ValueError("channels")
            for name, values in arrays.items():
                np.testing.assert_array_equal(saved[name], values, strict=True)
        if json.loads(gzip.decompress(BOOK.read_bytes())) != dict(
            **header, file=packet.digest(DATA), cases=rows
        ):
            raise ValueError("receipt")
    else:
        np.savez_compressed(DATA, **arrays)
        doc = dict(**header, file=packet.digest(DATA), cases=rows)
        raw = json.dumps(doc, separators=(",", ":")).encode()
        BOOK.write_bytes(gzip.compress(raw, mtime=0))
    print(N, "settlements,", len(arrays["hand"]), "writes,", 20 * N, "receivers checked")


def load():
    header = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = header.pop("cases")
    if header != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        str(k) for k in range(N)
    ]:
        raise ValueError("protocol")
    with np.load(DATA, allow_pickle=False) as stored:
        data = dict(stored)
    offset = 0
    for row in rows.values():
        info = row["info"]
        if row["law"] != law.LAW or info["level"] != 0 or info["passes"] < 1:
            raise ValueError("law or duration")
        end = offset + info["passes"]
        tape = {k: v[offset:end] for k, v in data.items()}
        signs = tape.pop("hand")
        runs.verify(row, tape, signs)
        yield info, tape
        offset = end
    if any(len(v) != offset for v in data.values()):
        raise ValueError("extra or missing records")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
