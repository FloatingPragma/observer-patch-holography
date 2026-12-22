"""Condition legal offer permutations and run the complete Thread process."""

from contextlib import contextmanager
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ...chime import sphere
from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import law, run
from ..payment.run import check_replay


HERE = Path(__file__).parent
SEED = 117093
FORK = 14
LAST = 78
RECEIVERS = (0, 319, 281, 53)
KEYS = ("A", "AX", "B", "BX")
PLAN = "ec5e17f9a778466f42702da69390bd930d5500f333e4afb8991ff1296ea9ba2d"
FRESH = ("A2", "AX2", "B2", "BX2", "AW2", "AXW2")
WAIT_PLAN = "82f6e0951b5d5612e3c12d4ee07068e6075544455d0e49606362e72e931b10ad"
PILOT = "2670f006ac0111930e94a05b2dfe36566d5eae247438df92d95d6640d3c7b571"
digest = run.booking.digest


def target():
    # Pilot A's recorded close on 14 with its double returned from 134 to 53.
    y = np.ones(320, dtype=int)
    y[[19, 25, 41, 53, 90, 95, 142, 145, 153, 155, 165, 231]] = 2
    y[[104, 180, 194, 203, 239, 253, 279]] = 0
    return y


def prescriptions():
    faces = sphere.sphere(2).tolist()
    edges = {}
    for i, row in enumerate(faces):
        for j, k in enumerate(row):
            edges.setdefault(tuple(sorted((row[j - 1], k))), []).append(i)
    a, b = np.array([edges[p] for p in sorted(edges)]).T
    y = target()
    if np.max(np.abs(y[a] - y[b])) > 1:
        raise ValueError("cannot hold opposite neighbours")
    order = y[a] - y[b]
    release = order.copy()
    for n in (61, 134):
        mask = ((a == n) | (b == n)) & (a != 53) & (b != 53)
        assert mask.sum() == 2 and not np.any(order[mask])
        release[mask] = np.where(a[mask] == n, 1, -1)
    return release, order


def choices(key):
    return dict(
        experiment=key,
        swaps=[211] if key.startswith("A") else [52, 398, 402],
        meter_stream=(
            1532001 + KEYS.index(key) if key in KEYS else 1532101 + FRESH.index(key)
        ),
        reverse_222="X" in key,
    )


@contextmanager
def condition(key):
    """Only the original contact draw stream is subject to fixed permutations."""
    first, rest = prescriptions()
    flip = choices(key)["reverse_222"]

    pause = "W" in key
    wait = first.copy()
    wait[[222, 224]] = -1

    class Opening(np.random.Generator):
        t = 0

        def normal(self, *, size):
            error = super().normal(size=size)
            if size == (2, 480):
                self.t += 1
                if self.t == FORK and flip:
                    error[:, 222] = error[::-1, 222].copy()
                if FORK < self.t <= LAST:
                    rule = first if self.t == FORK + 1 + int(pause) else rest
                    if pause and self.t == FORK + 1:
                        rule = wait
                    change = (rule != 0) & ((error[0] > error[1]) != (rule > 0))
                    error[:, change] = error[::-1, change].copy()
            elif size not in ((162, 4), 480):
                raise ValueError("unexpected random draw")
            return error

    generator = Opening(np.random.default_rng(SEED).bit_generator)

    def factory(seed):
        if seed != SEED:
            raise ValueError("unexpected opening")
        shuttle.np = np
        return generator

    proxy = SimpleNamespace(random=SimpleNamespace(default_rng=factory))
    with patch.object(shuttle, "np", proxy):
        yield generator


def execute(key, kernel=None):
    spec = choices(key)
    options = dict(exchange=(2, spec["swaps"]), meter_stream=spec["meter_stream"])
    with versions.active_reads(law.trigger), condition(key) as source:
        if kernel is None:
            output = shuttle.simulate(2, SEED, 0, late=True, **options)
        else:
            output = shuttle.settle(2, SEED, kernel, **options)
    log, tape, book = law._tag(*output)
    if source.t != log["passes"] or source.t <= LAST:
        raise ValueError("incomplete simulation")
    log["prepared"] = dict(plan=(WAIT_PLAN if key in FRESH else PLAN), **spec)
    return log, tape, book


def metadata(fresh=False):
    if fresh and digest(HERE / "WAIT_PLAN.md") != WAIT_PLAN:
        raise ValueError("changed wait plan")
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("comparison changed")
    return dict(
        plan=PLAN,
        pilot=PILOT,
        **(dict(wait=WAIT_PLAN) if fresh else {}),
        seed=SEED,
        collider=run.booking.KERNEL,
        kernel_sha256=run.KERNEL_HASH,
    )


def generate(repo, root, fresh=False):
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("kernel changed")
    meta = metadata(fresh)
    root.mkdir(parents=True, exist_ok=False)
    cases = {}
    with TemporaryDirectory() as temp:
        base = Path(temp)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        for key in FRESH if fresh else KEYS:
            sample = execute(key, base)
            check_replay(sample, execute(key))
            seals = run.check_copies(*sample)
            for home in RECEIVERS[2:]:
                _, _, _, seal = law.deliver(*sample, home)
                if seal["active_sha256"] != seals[0]["active_sha256"]:
                    raise ValueError("disagreeing receivers")
                seals.append(seal)
            log, tape, book = sample
            dest = root / key
            dest.mkdir()
            (dest / "home.json").write_text(
                json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
            )
            np.savez_compressed(dest / "pass.npz", **tape)
            np.savez_compressed(dest / "versions.npz", **book)
            cases[key] = dict(
                writes=log["passes"],
                strict=log["strict_repairs"],
                seals=seals,
                files={f: digest(dest / f) for f in run.booking.FILES},
            )
            print(key, log["passes"], log["strict_repairs"], flush=True)
    meta.update(numpy=np.__version__, cases=cases)
    (root / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")


def receive(root, key, who):
    meta = json.loads((root / "manifest.json").read_bytes())
    if any(meta[k] != v for k, v in metadata(key in FRESH).items()) or tuple(
        meta["cases"]
    ) != (FRESH if key in FRESH else KEYS):
        raise ValueError("changed archive")
    row = meta["cases"][key]
    dest = root / key
    if row["files"] != {f: digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("changed files")
    log = json.loads((dest / "home.json").read_bytes())
    if log["prepared"] != dict(
        plan=(WAIT_PLAN if key in FRESH else PLAN), **choices(key)
    ):
        raise ValueError("wrong preparation")
    with np.load(dest / "pass.npz") as m, np.load(dest / "versions.npz") as b:
        tape, book = dict(m), dict(b)
    law.audit(log, tape, book)
    info, meters, signs, seal = law.deliver(log, tape, book, who)
    if (
        "seed" in info
        or seal["receiver"] != who
        or seal not in row["seals"]
        or row["writes"] != info["passes"]
        or row["strict"] != info["strict_repairs"]
    ):
        raise ValueError("unverified receiver")
    return info, meters, signs


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:] == ["--fresh"])
