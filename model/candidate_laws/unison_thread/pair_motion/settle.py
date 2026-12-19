"""A conditional opening, complete Thread repair and two legal service orders."""

from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import sys

import numpy as np

from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import run, law
from ..caps import prepare, repeat
from ..payment.run import check_replay

HERE = Path(__file__).parent
PLAN = "56c017e9d87c1fd9af61d6f5dc3cca73be99786c694eaa7225e549084bdec611"
SEEDS = tuple(range(1591001, 1591025))
ARMS = ("pp", "pm", "mp", "mm")
HOMES = (47, 11)
DONORS = (46, 9)
INSIDE = (45, 10)
RECEIVERS = (0, 79, *HOMES)
digest = prepare.digest


def design(seed, q, arm):
    if seed not in SEEDS or q not in (-1, 1) or arm not in ARMS:
        raise ValueError("unregistered")
    pairs, pattern, cls = prepare.design()
    a, b = pairs.T
    initial = np.ones(80, dtype=int)
    f = prepare.source(pattern, arm)
    marked = f != 0
    initial[a[marked]] -= f[marked]
    initial[b[marked]] += f[marked]
    initial[list(DONORS)] += np.array([q, -q])
    rank = 2 + cls
    rank[cls == 0] = 0
    rank[cls == 2] = 5
    rank[[46, 44, 9, 8]] = 1
    rank[list(INSIDE)] = 4
    rank[list(HOMES)] = 6
    return initial, rank, pairs


@contextmanager
def opening(seed, initial, rank, pairs, q, bits):
    class Opening(np.random.Generator):
        stage = 0

        def integers(self, *args, **kwargs):
            draw = super().integers(*args, **kwargs)
            if self.stage or args != (7,) or kwargs != {"size": 80}:
                raise ValueError("wrong draw")
            self.stage = 1
            return np.array([0, 1, 6], dtype=draw.dtype)[initial]

        def permutation(self, n):
            if self.stage != 1 or n != 80:
                raise ValueError("wrong ballot")
            self.stage = 2
            return np.argsort(np.lexsort((super().permutation(n), rank)))

        turn = 0

        def normal(self, *, size):
            x = super().normal(size=size)
            if size == (2, len(pairs)):
                if self.turn == 0 or (self.turn == 1 and bits is not None):
                    for j, (h, target) in enumerate(zip(HOMES, (q, -q), strict=True)):
                        ids = np.flatnonzero(np.any(pairs == h, axis=1))
                        if len(ids) != 3:
                            raise ValueError("missing contact")
                        for i, e in enumerate(ids):
                            a, b = pairs[e]
                            if self.turn == 0:
                                if INSIDE[j] in (a, b):
                                    continue
                                keep = (h == a) == (target > 0)
                            else:
                                keep = (bits >> (3 * j + i)) & 1
                            if (x[0, e] > x[1, e]) != keep:
                                x[:, e] = x[::-1, e].copy()
                self.turn += 1
            return x

    used = []

    def start(value):
        if used or value != seed:
            raise ValueError("bad stream")
        shuttle.np = np
        g = Opening(np.random.default_rng(seed).bit_generator)
        used.append(g)
        return g

    with patch.object(
        shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=start))
    ):
        yield
        if len(used) != 1 or used[0].stage != 2:
            raise ValueError("incomplete opening")


def execute(seed, q, arm, bits=None, *, kernel=None, ballot=None):
    initial, rank, pairs = design(seed, q, arm)
    if ballot is not None:
        rank = np.asarray(ballot, dtype=int)
        if sorted(rank) != list(range(80)):
            raise ValueError("bad ballot")
    # Keep the same generator for the initial labels, ballot and subsequent
    # draws. The hand draws have their own ordinary Thread stream.
    with (
        versions.active_reads(law.trigger),
        opening(seed, initial, rank, pairs, q, bits),
    ):
        if kernel is None:
            sample = shuttle.simulate(1, seed, 0, late=True)
        else:
            sample = shuttle.settle(1, seed, kernel)
    return law._tag(*sample)


def pin(section):
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("different plan")
    return dict(
        plan=PLAN,
        kernel_sha256=run.KERNEL_HASH,
        collider=run.booking.KERNEL,
        section=section,
        selection=digest(HERE / "forecast.json") if section != "free" else None,
        **(
            {
                "control": digest(HERE / "BALLOT_PLAN.md"),
                "ballot_source": digest(HERE / "view/free/before.npz"),
            }
            if section == "ballot"
            else {}
        ),
        **(
            {"follow_up": digest(HERE / "STOCK_PLAN.md")}
            if section == "reverse"
            else {}
        ),
    )


def book(section):
    if section == "free":
        return {
            f"{seed}_{q}_{arm}": (seed, q, arm, None)
            for seed in SEEDS
            for q in (1, -1)
            for arm in ARMS
        }
    if section == "ballot":
        return {k: v for k, v in book("all").items() if v[:2] == (1591014, 1)}
    if section not in ("all", "reverse"):
        raise ValueError("unknown section")
    selection = json.loads((HERE / "forecast.json").read_bytes())["selected"]
    return {
        f"{seed}_{q}_{arm}_{bits:02}": (seed, q, arm, bits)
        for q in (1, -1)
        if (seed := selection[str(-q if section == "reverse" else q)]) is not None
        for bits in range(64)
        for arm in ARMS
    }


def one(job, ballot=None):
    kernel, root, key, setting = job
    sample = execute(*setting, kernel=kernel, ballot=ballot)
    check_replay(sample, execute(*setting, ballot=ballot))
    log, tape, book = sample
    seals = run.check_copies(*sample)
    for h in HOMES:
        _, _, _, seal = law.deliver(*sample, h)
        if seal["receiver"] != h or seal["active_sha256"] != seals[0]["active_sha256"]:
            raise ValueError("other history")
        seals.append(seal)
    dest = root / key
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    return key, dict(
        writes=log["passes"],
        strict=log["strict_repairs"],
        seals=seals,
        files={f: digest(dest / f) for f in run.booking.FILES},
    )


if __name__ == "__main__":
    section = sys.argv[1]
    task = one
    if section == "ballot":
        from functools import partial
        from . import packet

        ballot = packet.read("free")["1591006_1_pp"]["ballot"]
        task = partial(one, ballot=ballot)
    repeat.generate(
        Path(sys.argv[2]), Path(sys.argv[3]), book(section), pin(section), task=task
    )
