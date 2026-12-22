"""Run both legal orders. Pack all contact words, appointments and opening divergences."""

from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory
import json
import sys

import numpy as np

from ...chime import sphere
from .. import run, law
from ..seat_flux import packet as flux
from ..seat_stress import settle

HERE = Path(__file__).parent
KEYS = [str(i) for i in range(1981001, 1981017)]
BOOK = HERE / "receipts.json"
DATA = HERE / "deliveries.npz"


def identity():
    base = settle.pin()
    base["plan"] = run.booking.digest(HERE / "PLAN.md")
    return base


def one(base, key):
    sample = law.settle(1, int(key), base)
    late = law.simulate(1, int(key), late=True)
    settle.s.check_replay(sample, late)
    seals = run.check_copies(*sample)
    info, tape, _, stamp = law.deliver(*sample, 0)
    if "seed" in info or stamp != seals[0] or [s["receiver"] for s in seals] != [0, 79]:
        raise ValueError("wrong delivery")
    n = info["passes"]
    edges = flux.edges(info)
    words = sphere._codes(info).reshape(80, n, 3).transpose(1, 0, 2)
    mean = (tape["lo"] + tape["hi"]) / 2
    d = flux.divergence(mean, edges).reshape(n, 80)
    # Rebuild the incidence from delivered faces and both endpoint reports.
    sides = {}
    for home, face in enumerate(info["faces"]):
        for j in range(3):
            sides.setdefault(tuple(sorted((face[j - 1], face[j]))), []).append(home)
    np.testing.assert_array_equal(edges.T, [sides[edge] for edge in sorted(sides)])
    direct = np.zeros((n, 80))
    for col, edge in enumerate(sorted(sides)):
        a, b = sides[edge]
        direct[:, a] += mean[:, col]
        direct[:, b] -= mean[:, col]
    np.testing.assert_allclose(d, direct, atol=1e-11, rtol=0)
    packed = dict(
        ranks=info["ballots"],
        edges=edges,
        words=words,
        lab=tape["lab"],
        opening=info["initial_loads"],
    )
    fields = {key + "_" + k: np.asarray(v, dtype="u1") for k, v in packed.items()}
    fields[key + "_divergence"] = d
    receipt = dict(
        writes=n,
        strict=info["strict_repairs"],
        full=settle.run.old.feedback.full_digest(sample),
        seals=seals,
    )
    print(key, n, flush=True)
    return receipt, fields


def generate(repo):
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if run.sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("unexpected Collider")
    meta = identity()
    cases = {}
    arrays = {}
    with TemporaryDirectory(dir=HERE) as tmp:
        base = Path(tmp)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        for key in KEYS:
            cases[key], data = one(base, key)
            arrays.update(data)
    if BOOK.exists() or DATA.exists():
        with np.load(DATA, allow_pickle=False) as frozen:
            if set(frozen) != set(arrays):
                raise ValueError("different archives")
            for k, v in arrays.items():
                np.testing.assert_array_equal(frozen[k], v, strict=True)
    else:
        np.savez_compressed(DATA, **arrays)
    obj = dict(**meta, cases=cases, file=run.booking.digest(DATA))
    if BOOK.exists():
        if json.loads(BOOK.read_bytes()) != obj:
            raise ValueError("different receipts")
    else:
        BOOK.write_text(json.dumps(obj, indent=1) + "\n")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
