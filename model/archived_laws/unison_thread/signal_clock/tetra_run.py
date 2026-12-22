"""Execute the three further launches completely under both legal orders."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from . import packet
from .run import s, BASE, HERE, pin

SITES = [4, 328, 529, 1914]
SETTINGS = {328: (2, 1033, 1038), 529: (3, 361, 982), 1914: (2, 1212, 1215)}
VIEW = HERE / "tetra_view"


def meta():
    return dict(**pin(), geometry=s.digest(HERE / "TETRA_PLAN.md"))


def one(job):
    kernel, dest, key, (baseline, t, h, j) = job
    edge = int(key)

    def swap(index, pairs, ids, loads):
        if index + 1 == t:
            assert int(ids[pairs.index((h, j))]) == edge
            return ("swap", np.arange(len(ids)) == edge)
        return None

    with s.versions.active_reads(s.law.trigger):
        sample = s.law._tag(*s.shuttle.settle(3, 1663001, kernel, offer_order=swap))
        s.check_replay(
            sample,
            s.law._tag(*s.shuttle.simulate(3, 1663001, 0, late=True, offer_order=swap)),
        )
    seals = s.run.check_copies(*sample)
    observed = s.law.deliver(*sample, 0)[:3]
    before = packet.receive(baseline, BASE)
    _, data = packet.comparison(before, observed, t, h, j)
    n = len(data["diff"])
    tape = observed[1]
    if n < 20:
        raise ValueError("short history")
    file = dest / (key + ".npz")
    np.savez_compressed(
        file,
        diff=data["diff"],
        front=data["front"],
        lab=tape["lab"][:20].astype("<i2"),
        wins=tape["lo"][:20] > tape["hi"][:20],
        close=tape["close"][:n, SITES] - before[1]["close"][:n, SITES],
    )
    log = sample[0]
    print(key, log["passes"], flush=True)
    return key, dict(
        write=t,
        edge=edge,
        homes=[h, j],
        writes=log["passes"],
        strict=log["strict_repairs"],
        seals=seals,
        log=sha256(
            json.dumps(log, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        arrays=[
            {k: sha256(a.tobytes()).hexdigest() for k, a in columns.items()}
            for columns in sample[1:]
        ],
        file=s.digest(file),
    )


def load(view=VIEW):
    manifest = json.loads((view / "manifest.json").read_bytes())
    if any(manifest[k] != v for k, v in meta().items() if k != "numpy") or set(
        manifest["cases"]
    ) != set(map(str, SETTINGS)):
        raise ValueError("different run")
    result = {}
    for edge, (t, h, j) in SETTINGS.items():
        file = view / (str(edge) + ".npz")
        row = manifest["cases"][str(edge)]
        a, b = row["seals"]
        if (
            row["file"] != s.digest(file)
            or (row["edge"], row["write"], row["homes"], row["strict"])
            != (edge, t, [h, j], 183)
            or (a["receiver"], b["receiver"]) != (0, 1279)
            or a["active_sha256"] != b["active_sha256"]
            or a["last_repair"] != row["writes"]
            or b["last_repair"] != row["writes"]
        ):
            raise ValueError("incorrect delivery")
        with np.load(file) as f:
            result[edge] = dict(f)
        if len(result[edge]["diff"]) != min(443, row["writes"]):
            raise ValueError("missing comparisons")
    return result


if __name__ == "__main__":
    repo, baseline, dest = map(Path, sys.argv[1:])
    if s.digest(baseline / "manifest.json") != pin()["baseline"]:
        raise ValueError("wrong preparation")
    s.repeat.generate(
        repo,
        dest,
        {str(e): (baseline, *args) for e, args in SETTINGS.items()},
        meta(),
        task=one,
    )
