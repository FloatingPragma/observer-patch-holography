"""Only measured columns from complete, independently replayed Thread histories."""

from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from ...unison_loom import reader
from .. import run, law
from ..payment.run import check_replay
from ..caps import repeat

HERE = Path(__file__).parent
ROOT = HERE / "view"
digest = run.booking.digest
BOOK = {
    f"L{level}-{seed}": (level, seed)
    for level, n in ((1, 512), (2, 24))
    for seed in range(1680001 + 1000 * level, 1680001 + 1000 * level + n)
}


def pin():
    return dict(
        plan=digest(HERE / "PLAN.md"),
        kernel=run.KERNEL_HASH,
        collider=run.booking.KERNEL,
        numpy=np.__version__,
    )


@lru_cache(None)
def rings(level):
    faces = reader.sphere.sphere(level).tolist()
    partners = [sorted(x) for x in reader.sphere.adjacency(faces)]
    mesh = reader.layout(dict(level=level, faces=faces, partners=partners))
    ((v, edges, rev),) = [r for r in mesh.rings if r[1].shape[1] == 5]
    np.testing.assert_array_equal(v, np.arange(12))
    assert len(np.unique(edges)) == 60
    a, b = mesh.pair[edges].transpose(2, 0, 1)
    homes = np.where(rev, b, a)
    np.testing.assert_array_equal(np.roll(homes, -1, axis=1), np.where(rev, a, b))
    np.testing.assert_array_equal(homes[:, 0], homes.min(1))
    assert (homes[:, 1] < homes[:, -1]).all() and homes[0, 0] == 0
    return homes, edges, rev, mesh.port[edges]


def extract(head, tape):
    homes, edges, _, _ = rings(head["level"])
    code = (
        reader.sphere._codes(head)
        .reshape(len(head["faces"]), head["passes"], 3)
        .transpose(1, 0, 2)
    )
    return dict(
        word=code[:, homes[0]],
        lab=tape["lab"][:, homes[0]].astype("<i2"),
        offers=np.stack([tape[k][:, edges[0]] for k in ("lo", "hi")], -1),
        first=np.stack([tape[k][:1, edges] for k in ("lo", "hi")], -1),
        readings=tape["rate"][:1, :12],
        first_word=code[:1, homes],
        first_lab=tape["lab"][:1, homes].astype("<i2"),
    )


def one(job):
    kernel, root, key, (level, seed) = job
    sample = law.settle(level, seed, kernel)
    check_replay(sample, law.simulate(level, seed, late=True))
    seals = run.check_copies(*sample)
    info, tape, _, seal = law.deliver(*sample, 0)
    if (
        seal != seals[0]
        or "seed" in info
        or (sample[0]["level"], sample[0]["seed"]) != (level, seed)
    ):
        raise ValueError("origin")
    data = extract(info, tape)
    file = root / (key + ".npz")
    np.savez_compressed(file, **data)
    if seed % 32 == 0 or level == 2:
        print(key, info["passes"], flush=True)
    return key, dict(
        writes=info["passes"],
        strict=info["strict_repairs"],
        seals=seals,
        log=sha256(
            json.dumps(sample[0], sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        arrays=[
            {k: sha256(v.tobytes()).hexdigest() for k, v in item.items()}
            for item in sample[1:]
        ],
        file=digest(file),
    )


if __name__ == "__main__":
    repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
