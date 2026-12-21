"""Run controlled openings through unrestricted release, settlement and delivery."""

from contextlib import contextmanager
from functools import lru_cache
from io import BytesIO
from itertools import product
import json
from math import sqrt
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np

from .. import law, reader, run, window
from ..caps import repeat
from ..local_signal import feedback, packet
from ..payment.run import check_replay
from ..seat_stress.forecast import circuits

HERE = Path(__file__).parent
VIEW = HERE / "view"
SEEDS = {1: 1901001, 2: 1902001}
ARMS = ("low", "high", "mixed")
POWERS = (5, 11, 17)
LABELS = 8
BOOK = {f"{i:02}": s for i, s in enumerate(product(SEEDS, ARMS, POWERS, (-1, 1)))}


def pin():
    return dict(
        plan=run.booking.digest(HERE / "PLAN.md"),
        kernel=run.KERNEL_HASH,
        collider=run.booking.KERNEL,
        numpy=np.__version__,
    )


def mode(c, arm):
    """Use a spectral projector, independent of basis in a degenerate band."""
    root = np.sqrt(6 / np.abs(c).sum(axis=1))
    b = root[:, None] * c
    values, basis = np.linalg.eigh(b @ b.T)
    if np.count_nonzero(abs(values) < 1e-10) != 1:
        raise ValueError("unexpected zero mode")
    levels = dict(low=values[1], high=values[-1])
    use = ("low", "high") if arm == "mixed" else (arm,)
    v = np.zeros(len(c))
    p = np.zeros(c.shape[1])
    for name in use:
        lam = levels[name]
        columns = basis[:, abs(values - lam) < 1e-10]
        lengths = np.linalg.norm(columns, axis=1)
        anchor = np.flatnonzero(lengths >= lengths.max() - 1e-10)[0]
        u = columns @ columns[anchor] / lengths[anchor]
        v += u
        p += b.T @ u / lam
    return root, v / sqrt(len(use)), p / np.max(abs(p)), [float(levels[k]) for k in use]


@lru_cache(None)
def design(level, arm):
    faces = reader.sphere.sphere(level).tolist()
    mesh = reader.field.layout(
        dict(
            level=level,
            faces=faces,
            partners=[sorted(a) for a in reader.sphere.adjacency(faces)],
        )
    )
    a, b = mesh.pair.T
    rule = (
        (a == 0).astype(int)
        - (b == 0).astype(int)
        - (a == 1).astype(int)
        + (b == 1).astype(int)
    )
    if np.count_nonzero(rule) != 6 or np.max(abs(rule)) != 1:
        raise ValueError("need two disjoint stars")
    c = circuits(mesh)[1]
    return rule, mode(c, arm)[2]


def _opening_draws(expected, lo, hi):
    """Recover only the imposed opening inputs after checking the seeded design."""
    offered = np.stack((lo, hi))
    scale = sqrt(6)
    if (
        offered.shape != expected.shape
        or offered.dtype != expected.dtype
        or not np.allclose(offered, scale * expected, rtol=0, atol=1e-13)
    ):
        raise ValueError("opening differs from the prescribed drive")
    # Shuttle multiplies by sqrt(6) at zero initial electric field.
    # Numerical eigensolvers can differ in the last bits of the drive.
    draws = offered / scale
    if not np.array_equal(scale * draws, offered):
        raise ValueError("opening cannot be reproduced by the offer scale")
    return draws


@contextmanager
def prepare(setting, *, opening=None):
    """Only initial loads, first contrast and six held offer orders change."""
    level, arm, power, side = setting
    seed = SEEDS[level]
    rule, pulse = design(level, arm)
    sources = []

    class Draws(np.random.Generator):
        label = 0
        initialized = False

        def integers(self, *args, **kwargs):
            values = super().integers(*args, **kwargs)
            if self.initialized or args != (7,) or kwargs != {"size": 20 * 4**level}:
                raise ValueError("unexpected initialization")
            self.initialized = True
            values.fill(1)
            values[0], values[1] = 6, 0
            return values

        def normal(self, *, size):
            raw = super().normal(size=size)
            if size == (2, len(rule)):
                self.label += 1
                if self.label <= LABELS:
                    swap = (rule != 0) & ((raw[0] > raw[1]) != (rule > 0))
                    raw[:, swap] = raw[::-1, swap].copy()
                if self.label == 1:
                    b = np.sign(raw[0] - raw[1])
                    mean = raw.mean(axis=0)
                    half = 2.0 ** (-power) * (2 * b + side * pulse) / sqrt(2)
                    raw[0] = mean + half
                    raw[1] = mean - half
                    if opening is not None:
                        return _opening_draws(raw, *opening)
            elif size not in ((10 * 4**level + 2, 4), len(rule)):
                raise ValueError("unexpected errors")
            return raw

    def start(value):
        if value != seed or sources:
            raise ValueError("unexpected stream")
        # The hand uses its ordinary independent generator.
        law.shuttle.np = np
        sources.append(Draws(np.random.default_rng(value).bit_generator))
        return sources[0]

    with patch.object(
        law.shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=start))
    ):
        yield
    if not sources or not sources[0].initialized or sources[0].label <= LABELS:
        raise ValueError("missing release")


def execute(setting, kernel=None):
    level = setting[0]
    with prepare(setting):
        if kernel is None:
            return law.simulate(level, SEEDS[level], late=True)
        return law.settle(level, SEEDS[level], kernel)


def replay_opening(setting, lo, hi):
    """Use exactly the two imposed first offers. Regenerate all later readings."""
    level = setting[0]
    with prepare(setting, opening=(lo, hi)):
        return law.simulate(level, SEEDS[level], late=True)


def extract(sample, setting):
    seals = run.check_copies(*sample)
    info, tape, hands, seal = law.deliver(*sample, 0)
    if seal != seals[0] or "seed" in info or info["passes"] <= LABELS:
        raise ValueError("wrong delivery")
    header, t = window.through(info, tape, LABELS)
    data = dict(
        header=np.array(json.dumps(header, sort_keys=True)),
        lab=t["lab"],
        rates=tape["rate"][:LABELS],
        lo=t["lo"][0],
        hi=t["hi"][0],
        hands=hands[:LABELS],
    )
    return data, dict(
        setting=list(setting),
        writes=info["passes"],
        strict=info["strict_repairs"],
        full=feedback.full_digest(sample),
        seals=seals,
    )


def one(job):
    kernel, folder, key, setting = job
    sample = execute(setting, kernel)
    check_replay(sample, execute(setting))
    data, record = extract(sample, setting)
    path = folder / (key + ".npz")
    np.savez_compressed(path, **data)
    print(key, setting, record["writes"], flush=True)
    return key, dict(record, file=run.booking.digest(path))


def load(view=VIEW, replay=False):
    meta = json.loads((view / "manifest.json").read_bytes())
    cases = meta.pop("cases")
    if meta != pin() or list(cases) != list(BOOK):
        raise ValueError("unexpected preparation")
    with ZipFile(view / "recordings.zip") as archive:
        if archive.namelist() != [k + ".npz" for k in BOOK]:
            raise ValueError("different recordings")
        for name, setting in BOOK.items():
            raw = archive.read(name + ".npz")
            row = cases[name]
            if (
                row["setting"] != list(setting)
                or run.sha256(raw).hexdigest() != row["file"]
            ):
                raise ValueError("altered recording")
            with np.load(BytesIO(raw), allow_pickle=False) as f:
                data = dict(f)
            if replay:
                sample = replay_opening(setting, data["lo"], data["hi"])
                new, receipt = extract(sample, setting)
                if row != dict(receipt, file=row["file"]) or data.keys() != new.keys():
                    raise ValueError("different replay")
                for k in data:
                    np.testing.assert_array_equal(data[k], new[k], strict=True)
            yield setting, data, row


if __name__ == "__main__":
    repo, folder, dest = map(Path, sys.argv[1:])
    repeat.generate(repo, folder, BOOK, pin(), task=one)
    packet.pack(folder, dest, BOOK)
