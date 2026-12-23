"""Independently test one particularly informative reciprocal exchange."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import rel_entr

from . import detector, generate, replay, records

KEY = "L2-40234002"
WRITE = 21
HOMES = [31, 29]
STREAMS = list(range(640, 896))


def select(data, eps):
    ids, p, a, r = detector.predict(data, eps)
    q = np.clip(p, a - r, a + r)
    divergence = rel_entr(p, q) + rel_entr(1 - p, 1 - q)
    scores = divergence.reshape(-1, 2).sum(axis=1)
    first = 2 * int(np.argmax(scores))
    use = slice(first, first + 2)
    ix = ids[use]
    if not (
        (data["booking"][ix] == KEY)
        & (data["write"][ix] == WRITE)
        & (data["end"][ix] == HOMES)
        & (data["source"][ix] == HOMES[::-1])
    ).all():
        raise ValueError("different optimal pair")
    return (
        p[use],
        a[use],
        r[use],
        dict(expected_panel=float(scores.sum()), expected_pair=float(scores.max())),
    )


def audit(args):
    root, original, kernel, streams = args
    pin, (info, tape, s) = records.panel.receive(original / "spindle", KEY)
    payload = (original / "spindle/manifest.json").read_bytes()
    if sha256(payload).hexdigest() != records.pinned(records.replay)["spindle"]:
        raise ValueError("unrecognized original manifest")
    ledger = json.loads(payload)
    if pin != ledger[KEY]:
        raise ValueError("different original")
    trials = {}
    with replay.control.archive_math.arithmetic(kernel):
        for stream in streams:
            path = root / str(stream)
            row = replay.independent(path, KEY, stream)
            other, (log, contrast, signs) = records.panel.receive(path, KEY)
            if info != log or row != other or tape.keys() != contrast.keys():
                raise ValueError("changed ordinary record")
            for name in tape:
                np.testing.assert_array_equal(tape[name], contrast[name], strict=True)
            np.testing.assert_array_equal(s != 0, signs != 0)
            y = signs[WRITE - 1, HOMES]
            if not np.isin(y, [-1, 1]).all():
                raise ValueError("missing sign")
            trials[stream] = (row, y > 0)
    return trials


def experiment(root, original, kernel, data, eps, workers):
    p, a, r, summary = select(data, eps)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        blocks = pool.map(
            audit,
            [(root, original, kernel, STREAMS[j::workers]) for j in range(workers)],
        )
        trials = {s: v for block in blocks for s, v in block.items()}
    manifest = {s: trials[s][0] for s in STREAMS}
    payload = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode()
    (root / "manifest.json").write_bytes(payload)
    y = np.vstack([trials[s][1] for s in STREAMS])
    return dict(
        booking=KEY,
        write=WRITE,
        homes=HOMES,
        manifest=sha256(payload).hexdigest(),
        runs=len(y),
        plus=y.sum(axis=0).tolist(),
        ordinary=p.tolist(),
        alternate=a.tolist(),
        pad=r.tolist(),
        against_box=detector.bet(y, p, a, r),
        against_opening=detector.bet(y, a, p, eps),
        **summary,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    for name in ("ldc", "root", "original", "panel", "results"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--workers", type=int, default=3)
    cli.add_argument("--existing", action="store_true")
    opt = cli.parse_args()
    if not opt.existing:
        generate.settle(
            opt.ldc.resolve(),
            opt.root.resolve(),
            opt.workers,
            [f"{KEY}@{s}" for s in STREAMS],
        )
    with np.load(opt.panel, allow_pickle=False) as archive:
        data = dict(archive)
    eps = json.loads(opt.results.read_bytes())["tolerance"]
    print(
        json.dumps(
            experiment(
                opt.root, opt.original, opt.ldc / "docs/kernel", data, eps, opt.workers
            ),
            indent=2,
            allow_nan=False,
        )
    )
