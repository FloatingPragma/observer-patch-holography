"""Two whole matched repairs, conditioned only by swapping one first pair."""

from pathlib import Path
import sys
import json

import numpy as np
from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import law, run
from ..caps import repeat
from ..payment.run import check_replay
from . import select


def pin():
    return dict(
        collider=run.booking.KERNEL,
        kernel=run.KERNEL_HASH,
        selection=select.digest(select.HERE / "selection.json"),
    )


def one(job):
    kernel, root, name, setting = job
    level, seed, edge = setting
    swap = None if edge is None else (1, edge if isinstance(edge, list) else [edge])
    with versions.active_reads(law.trigger):
        sample = law._tag(*shuttle.settle(level, seed, kernel, exchange=swap))
        check_replay(
            sample,
            law._tag(*shuttle.simulate(level, seed, 0, late=True, exchange=swap)),
        )
    seals = run.check_copies(*sample)
    log, tape, book = sample
    dest = root / name
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    print(name, edge, log["passes"], flush=True)
    return name, dict(
        edge=edge,
        writes=log["passes"],
        seals=seals,
        files={f: select.digest(dest / f) for f in run.booking.FILES},
    )


if __name__ == "__main__":
    settings = select.report()
    if settings != json.loads((select.HERE / "selection.json").read_bytes()):
        raise ValueError("different selection")
    s = settings["choice"]
    lcode, number = s["key"].split("-")
    treatments = {tag: (int(lcode[1:]), int(number), s[tag]) for tag in ("even", "odd")}
    repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), treatments, pin(), task=one)
