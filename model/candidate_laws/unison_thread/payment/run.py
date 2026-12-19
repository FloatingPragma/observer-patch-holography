"""Complete Thread settlements on two prescribed opening configurations."""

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
from ...unison.candidate import appointments
from ...unison_shuttle import law as shuttle
from .. import law, run

HERE = Path(__file__).parent
ROOT = HERE / "records"
SEED = 1521001
KEYS = ("A", "B", "reverse-A", "reverse-B")
PLAN = "85c3c8436b27758a02441fef8f2d348012d943c44d6335ff9789a0bf60e14d21"
digest = run.booking.digest


def design(key):
    """Use only topology and opening ballots. No offers have been drawn."""
    faces = sphere.sphere(1).tolist()
    rng = np.random.default_rng(SEED)
    rng.integers(7, size=len(faces))  # draw positions consumed before ballots
    graph = sphere.adjacency(faces)
    info = dict(
        faces=faces, neighbors=graph, ballots=rng.permutation(len(faces)).tolist()
    )
    _, pairs, ids, *_ = appointments(info)
    i, j = pairs[0]
    sites = [i, j]
    for a in range(len(faces)):
        if a not in sites and not set(graph[a]).intersection(sites):
            sites.append(a)
            if len(sites) == 5:
                break
    _, _, k, m, n = sites
    initial = np.ones(len(faces), dtype=int)
    initial[[j, m]] = 2
    initial[[i if key.endswith("A") else k, n]] = 0
    signs = np.random.default_rng([SEED, 1]).integers(2, size=len(ids)).astype(bool)
    for (a, b), edge in zip(pairs, ids, strict=True):
        if (a, b) == (i, j):
            signs[edge] = not key.startswith("reverse")
        elif a in (i, j, m) or b in (k, n):
            signs[edge] = True
        elif b in (i, j, m) or a in (k, n):
            signs[edge] = False
    return sites, initial, signs, int(ids[0])


@contextmanager
def opening(loads, expected_seed=SEED):
    """Condition only Shuttle's first load draw in a single experiment process."""
    values = np.asarray(loads)
    if values.shape != (80,) or not np.isin(values, [0, 1, 2]).all():
        raise ValueError("expected one legal opening load per home")
    consumed = False

    class Opening(np.random.Generator):
        def integers(self, *args, **kwargs):
            nonlocal consumed
            draw = super().integers(*args, **kwargs)
            if consumed:
                return draw
            if args != (7,) or kwargs != {"size": 80}:
                raise ValueError("unexpected load draw")
            consumed = True
            # The seven equally likely labels encode [0, 1, 1, 1, 1, 1, 2].
            return np.array([0, 1, 6], dtype=draw.dtype)[values.astype(int)]

    def first_stream(seed):
        if seed != expected_seed:
            raise ValueError("unexpected opening seed")
        shuttle.np = np  # All further streams, including hands, remain ordinary.
        return Opening(np.random.default_rng(seed).bit_generator)

    proxy = SimpleNamespace(random=SimpleNamespace(default_rng=first_stream))
    with patch.object(shuttle, "np", proxy):
        yield
        if not consumed:
            raise ValueError("missing opening draw")


def execute(key, kernel=None):
    sites, initial, signs, edge = design(key)

    def order(t, pairs, ids, loads):
        if t:
            return None
        if pairs[0] != tuple(sites[:2]) or ids[0] != edge:
            raise ValueError("unexpected opening appointment")
        return "sign", signs

    with versions.active_reads(law.trigger), opening(initial):
        if kernel is None:
            sample = shuttle.simulate(1, SEED, 0, late=True, offer_order=order)
        else:
            sample = shuttle.settle(1, SEED, kernel, offer_order=order)
    log, tape, book = law._tag(*sample)
    log["prepared"] = dict(plan=PLAN, arm=key)
    return log, tape, book


def check_replay(sample, other):
    if sample[0] != other[0]:
        raise ValueError("different journals")
    for a, b in zip(sample[1:], other[1:], strict=True):
        if a.keys() != b.keys():
            raise ValueError("different columns")
        for name in a:
            np.testing.assert_array_equal(a[name], b[name], strict=True)


def metadata():
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed comparison plan")
    return dict(
        plan=PLAN, seed=SEED, collider=run.booking.KERNEL, kernel_sha256=run.KERNEL_HASH
    )


def generate(repo, root):
    kernel = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(kernel).hexdigest() != run.KERNEL_HASH:
        raise ValueError("wrong kernel")
    meta = metadata()
    cases = {}
    root.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(kernel)
        (base / "package.json").write_text('{"type":"module"}')
        for key in KEYS:
            sample = execute(key, base)
            check_replay(sample, execute(key))
            seals = run.check_copies(*sample)
            info, tape, book = sample
            dest = root / key
            dest.mkdir()
            (dest / "home.json").write_text(
                json.dumps(info, sort_keys=True, separators=(",", ":")) + "\n"
            )
            np.savez_compressed(dest / "pass.npz", **tape)
            np.savez_compressed(dest / "versions.npz", **book)
            cases[key] = dict(
                writes=info["passes"],
                strict=info["strict_repairs"],
                seals=seals,
                files={f: digest(dest / f) for f in run.booking.FILES},
            )
            print(key, info["passes"], info["strict_repairs"], flush=True)
    meta.update(numpy=np.__version__, cases=cases)
    (root / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")


def receive(root, key, receiver, replay=False):
    meta = json.loads((root / "manifest.json").read_bytes())
    if any(meta[k] != v for k, v in metadata().items()) or tuple(meta["cases"]) != KEYS:
        raise ValueError("incorrect manifest")
    row = meta["cases"][key]
    dest = root / key
    if {f: digest(dest / f) for f in run.booking.FILES} != row["files"]:
        raise ValueError("different archive")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    if replay:
        check_replay((log, tape, book), execute(key))
    law.audit(log, tape, book)
    info, meters, hands, seal = law.deliver(log, tape, book, receiver)
    if (
        "seed" in info
        or seal["receiver"] != receiver
        or seal not in row["seals"]
        or row["writes"] != info["passes"]
        or row["strict"] != info["strict_repairs"]
    ):
        raise ValueError("unverified delivery")
    return info, meters, hands


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
