"""Full Collider settlements and delivery receipts for observer 3."""

import gzip
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ...unison_knot import runs
from ...unison_reply import packet
from ...unison_thread import run
from .. import clock, law
from . import predict

HERE = predict.HERE
BOOK = HERE / "receipts.json.gz"
DATA = HERE / "records.npz"


def pins():
    return dict(
        prior=clock.pins("placement"),
        files={
            name: packet.digest(HERE / name)
            for name in (
                "PLAN.md",
                "predict.py",
                "forecast.json",
                "collect.py",
                "../../chime/ports.py",
                "../../unison_spindle/repair.mjs",
            )
        },
        collider=run.booking.KERNEL,
        kernel=run.KERNEL_HASH,
        steps=clock.STEPS,
    )


def generate(repo):
    if json.loads(predict.FILE.read_bytes()) != predict.predictions():
        raise ValueError("wrong forecast")
    p = pins()
    kernel = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    rows, parts = {}, {}
    with TemporaryDirectory(dir=HERE) as folder:
        # Same pinned Collider as packet.collider, with temporary files here.
        source = Path(folder) / run.KERNEL_FILE
        source.parent.mkdir(parents=True)
        source.write_bytes(kernel)
        if packet.digest(source) != run.KERNEL_HASH:
            raise ValueError("wrong kernel")
        (Path(folder) / "package.json").write_text('{"type":"module"}')
        for index, ray in enumerate(predict.settings(predict.angles())[0]):
            # Each midpoint calls clock.execute, which runs law.settle from scratch.
            for key, row, tape in clock.scan((folder, index, ray)):
                rows[key] = row
                for label, values in tape.items():
                    parts.setdefault(label, []).append(values)
    if pins() != p:
        raise ValueError("inputs changed")
    arrays = {key: np.concatenate(v) for key, v in parts.items()}
    if BOOK.exists() or DATA.exists():
        with np.load(DATA, allow_pickle=False) as stored:
            if set(stored) != set(arrays):
                raise ValueError("different channels")
            for label, array in arrays.items():
                np.testing.assert_array_equal(stored[label], array, strict=True)
        if json.loads(gzip.decompress(BOOK.read_bytes())) != dict(
            **p, file=packet.digest(DATA), cases=rows
        ):
            raise ValueError("reproduction changed")
    else:
        np.savez_compressed(DATA, **arrays)
        data = dict(**p, file=packet.digest(DATA), cases=rows)
        raw = json.dumps(data, allow_nan=False, separators=(",", ":"))
        BOOK.write_bytes(gzip.compress(raw.encode(), mtime=0))
    print(len(rows), "settlements,", len(arrays["hand"]), "active writes")


def read():
    header = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = header.pop("cases")
    expected = [
        (index, k) for index in range(len(predict.PROBES)) for k in range(clock.STEPS)
    ]
    if header != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(clock.name, expected)
    ):
        raise ValueError("protocol")
    with np.load(DATA, allow_pickle=False) as stored:
        arrays = dict(stored)
    if any(len(v) != len(rows) for v in arrays.values()):
        raise ValueError("expected one active write per case")
    info, ref, hand = predict.opening()
    settings, _ = predict.settings(predict.angles())
    intervals = [[0.0, 1.0] for _ in settings]
    for j, arm in enumerate(expected):
        index, _ = arm
        row = rows[clock.name(arm)]
        tape = {name: v[j : j + 1] for name, v in arrays.items()}
        active = tape.pop("hand")
        if row["law"] != law.LAW or info != row["info"] or info["passes"] != 1:
            raise ValueError("wrong opening")
        runs.verify(row, tape, active)
        if set(tape) != set(ref) or active[0, 0] != hand[0, 0]:
            raise ValueError("unexpected channels or unrelated sign change")
        for key, data in ref.items():
            if key != "view":
                np.testing.assert_array_equal(tape[key], data, strict=True)
            else:
                rays = data.copy()
                rays[0, 3] = settings[index]
                np.testing.assert_allclose(tape[key], rays, rtol=0, atol=1e-12)
        limits = intervals[index]
        if row["probe"] != sum(limits) / 2 or active[0, 3] not in (-1, 1):
            raise ValueError("bisection")
        limits[int(active[0, 3] < 0)] = row["probe"]
    return intervals


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
