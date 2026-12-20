"""Paired first-offer preparations. Every pass still uses Thread."""

from contextlib import contextmanager
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np

from ..reader import arrangements, sphere
from ..seat_joint import run
from .settle import HERE, s, pin as source

VIEW = HERE / "cross_view"
STEPS = (0.0, 0.25, -0.25, 1 / 32, -1 / 32, 1 / 256, -1 / 256)
BOOK = {f"{i}{k}": (d, k) for i, d in enumerate(STEPS) for k in range(8)}
HOMES = (104, 105, 107, 242)


def pin():
    return dict(
        **source(),
        followup=s.digest(HERE / "CROSS_PLAN.md"),
        base=s.digest(run.VIEW / "manifest.json"),
    )


@contextmanager
def treatment(d, mask, edge_id=408):
    used = []

    class Offers(np.random.Generator):
        label = 0

        def normal(self, *, size):
            raw = super().normal(size=size)
            if size == (2, 480):
                self.label += 1
                if self.label == 1 and d:
                    shift = d * (raw[0, edge_id] - raw[1, edge_id]) / 2
                    raw[:, edge_id] += (shift, -shift)
                if self.label == 3:
                    for k, edge in enumerate([168, 308, 310]):
                        if mask & (1 << k):
                            raw[:, edge] = raw[::-1, edge].copy()
            elif size not in ((162, 4), 480):
                raise ValueError("unexpected draws")
            return raw

    def initialize(seed):
        if seed != run.SEED or used:
            raise ValueError("opening")
        run.old.feedback.shuttle.np = np
        used.append(Offers(np.random.default_rng(seed).bit_generator))
        return used[0]

    with patch.object(
        run.old.feedback.shuttle,
        "np",
        SimpleNamespace(random=SimpleNamespace(default_rng=initialize)),
    ):
        yield
    if len(used) != 1 or used[0].label < 4:
        raise ValueError("short treatment")


def execute(setting, kernel=None):
    with treatment(*setting):
        return (
            s.law.simulate(2, run.SEED, late=True)
            if kernel is None
            else s.law.settle(2, run.SEED, kernel)
        )


def packet(sample, setting):
    seals = s.run.check_copies(*sample)
    for home in HOMES:
        info, tape, sign, receipt = s.law.deliver(*sample, home)
        if "seed" in info or seals[0]["active_sha256"] != receipt["active_sha256"]:
            raise ValueError("different delivery")
        seals.append(receipt)
    full = run.old.feedback.full_digest(sample)
    if not setting[0]:
        base = json.loads((run.VIEW / "manifest.json").read_bytes())["cases"][
            f"{setting[1]:03}"
        ]
        if full != base["full"]:
            raise ValueError("not the archived mask")
    header = {
        k: info[k]
        for k in ("faces", "neighbors", "ballots", "partners", "initial_loads", "level")
    }
    mesh, _, _, a, _, x = arrangements(info, tape["lab"])
    words = sphere._codes(info).reshape(mesh.n, -1, 3)[:, :3].transpose(1, 0, 2)
    data = dict(
        header=np.array(json.dumps(header, sort_keys=True)),
        lab=tape["lab"][:3],
        word=words,
        sign=sign[:3],
        gain=(x - a)[:3].astype("i1"),
        lo=tape["lo"][:4],
        hi=tape["hi"][:4],
        close=tape["close"][:3],
        rate=tape["rate"][:4],
        consent=np.asarray(info["stop_flags"][:4]),
    )
    return data, dict(
        setting=list(setting),
        writes=info["passes"],
        strict=info["strict_repairs"],
        full=full,
        seals=seals,
    )


def one(job):
    kernel, root, key, setting = job
    sample = execute(setting, kernel)
    s.check_replay(sample, execute(setting))
    data, meta = packet(sample, setting)
    name = root / (key + ".npz")
    np.savez_compressed(name, **data)
    return key, dict(meta, file=s.digest(name))


def read(replay=False):
    manifest = json.loads((VIEW / "manifest.json").read_bytes())
    cases = manifest.pop("cases")
    if manifest != pin() or cases.keys() != BOOK.keys():
        raise ValueError("different plans, treatments or source")
    with ZipFile(VIEW / "recordings.zip") as archive:
        for key, setting in BOOK.items():
            raw = archive.read(key + ".npz")
            meta = cases[key]
            if (
                meta["setting"] != list(setting)
                or sha256(raw).hexdigest() != meta["file"]
            ):
                raise ValueError("treatment")
            with np.load(BytesIO(raw), allow_pickle=False) as saved:
                record = dict(saved)
            if replay:
                rebuilt, receipt = packet(execute(setting), setting)
                if meta != dict(receipt, file=meta["file"]):
                    raise ValueError("different replay")
                for name, val in rebuilt.items():
                    np.testing.assert_array_equal(val, record[name], strict=True)
            yield record


if __name__ == "__main__":
    root = Path(sys.argv[2])
    s.repeat.generate(Path(sys.argv[1]), root, BOOK, pin(), task=one)
    run.old.packet.pack(root, Path(sys.argv[3]), BOOK)
