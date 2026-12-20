"""Full random settlements, two legal orderings, two sealed deliveries."""

from contextlib import contextmanager
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ..unison_thread import law as thread, run
from ..unison_thread.local_signal.feedback import full_digest
from . import law, records

HERE = Path(__file__).parent
KEYS = tuple(map(str, range(1990001, 1990007)))
BOOK = HERE / "receipts.json"
DATA = HERE / "deliveries.npz"
digest = run.booking.digest


@contextmanager
def collider(repo):
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("unexpected forward pass")
    with TemporaryDirectory(dir=HERE) as d:
        base = Path(d)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        yield base


def pin():
    return dict(
        collider=run.booking.KERNEL,
        kernel=run.KERNEL_HASH,
        numpy=np.__version__,
        files={
            k: digest(HERE / k)
            for k in ("PLAN.md", "LOCAL_PLAN.md", "law.py", "records.py")
        },
    )


def settle(base, seed, *, control=False, phase=None, exchange=None, extra=()):
    if control and (phase is not None or exchange is not None):
        raise ValueError("ordinary control only")
    driver, reader = (thread, thread) if control else (law, records)
    opts = {} if control else dict(phase=phase, exchange=exchange)
    sample = driver.settle(0, seed, base, **opts)
    late = driver.simulate(0, seed, late=True, **opts)
    if sample[0] != late[0] or full_digest(sample) != full_digest(late):
        raise ValueError("changed settlement under legal service")
    for x, y in zip(sample[1:], late[1:], strict=True):
        if x.keys() != y.keys():
            raise ValueError("different channels")
        for k, v in x.items():
            np.testing.assert_array_equal(v, y[k], strict=True)
    reader.audit(*sample)
    info, tape, hand, seal = reader.deliver(*sample, 0)
    seals = [seal]
    for home in (19, *extra):
        last, two, again, end = reader.deliver(*sample, home)
        if (
            info != last
            or "seed" in info
            or seal["active_sha256"] != end["active_sha256"]
        ):
            raise ValueError("disagreement")
        np.testing.assert_array_equal(hand, again, strict=True)
        for k, v in tape.items():
            np.testing.assert_array_equal(v, two[k], strict=True)
        seals.append(end)
    meta = dict(
        law=sample[0]["law"],
        full=full_digest(sample),
        writes=info["passes"],
        strict=info["strict_repairs"],
        seals=seals,
    )
    return meta, dict(
        info=np.array(json.dumps(info, sort_keys=True)), hand=hand, **tape
    )


def save(book, data, meta, arrays):
    if data.exists() or book.exists():
        with np.load(data, allow_pickle=False) as f:
            if set(f.files) != set(arrays):
                raise ValueError("missing readings")
            for k, v in arrays.items():
                np.testing.assert_array_equal(v, f[k], strict=True)
        if json.loads(book.read_bytes()) != dict(**meta, file=digest(data)):
            raise ValueError("receipt")
        return
    np.savez_compressed(data, **arrays)
    book.write_text(json.dumps(dict(**meta, file=digest(data)), indent=1) + "\n")


def generate(repo):
    cases = {}
    arrays = {}
    with collider(repo) as base:
        for key in KEYS:
            for tag in ("reply", "thread"):
                name = tag + key
                cases[name], vals = settle(base, int(key), control=tag == "thread")
                arrays.update({name + "_" + k: v for k, v in vals.items()})
                print(name, cases[name]["writes"], flush=True)
    save(BOOK, DATA, dict(**pin(), cases=cases), arrays)


def unpack(f, name):
    x = {k[len(name) + 1 :]: f[k] for k in f.files if k.startswith(name + "_")}
    info = json.loads(x.pop("info").item())
    hand = x.pop("hand")
    if "seed" in info or hand.shape != (info["passes"], 20):
        raise ValueError("delivery")
    return info, x, hand


def load(control=False):
    book = json.loads(BOOK.read_bytes())
    cases = book.pop("cases")
    if book != dict(**pin(), file=digest(DATA)):
        raise ValueError("pin")
    with np.load(DATA, allow_pickle=False) as f:
        for key in KEYS:
            name = ("thread" if control else "reply") + key
            info, tape, h = unpack(f, name)
            row = cases[name]
            if row["writes"] != info["passes"] or [
                s["receiver"] for s in row["seals"]
            ] != [0, 19]:
                raise ValueError("wrong receivers")
            yield key, info, tape, h


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
