"""Direct terminal records without prefix decoding, including the whole-swap control."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...research.free_records.box import cli
from ..local_energy.binding import apparatus
from . import invariant, trio


def launch(priority, source, steps):
    n = len(priority) + 1
    sweep = sorted(range(n - 1), key=priority.__getitem__)
    layers, _ = invariant.align(priority)
    prefix = [j for layer in layers for j in layer]
    request = [[n, len(prefix), len(source), steps], prefix, sweep, *source]
    data = "".join(" ".join(map(str, row)) + "\n" for row in request)
    with TemporaryDirectory() as root:
        exe = Path(root) / "release"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                exe,
            ],
            check=True,
        )
        out = subprocess.run(
            [exe], input=data, check=True, text=True, capture_output=True
        )
    rows = np.array(
        [[float(v) for v in row.split()] for row in out.stdout.splitlines()]
    )
    np.testing.assert_allclose(rows[:, 1], 1, rtol=0, atol=1e-10)
    return rows


def support(chart, cert):
    prefix, _ = invariant.align(chart["priority"])
    lo, hi = cert["indices"]

    def extend(layer):
        nonlocal lo, hi
        lo -= int(lo - 1 in layer)
        hi += int(hi in layer)

    for layer in reversed(prefix):
        extend(layer)
    out = dict(start=[lo, hi])
    for t, layer in enumerate(chart["layers"] * 50, 1):
        extend(layer)
        if t in (280, 350):
            out[str(t)] = [lo, hi]
        if lo == 0 or hi == 456:
            out.setdefault("first_possible_end", t)
    return out


def read(mounted=False):
    chart = apparatus(mounted)
    cert = trio.read(mounted)
    taper, modes = trio.prepare()
    src = [
        (*(trio.FIRST + 2 * k + i for i in x), (-1) ** k * t * a, (-1) ** k * t * b)
        for k, t in enumerate(taper)
        for x, (a, b) in modes.items()
    ]
    steps = cert["alternating_counts"] // 2
    rows = launch(chart["priority"], src, steps)
    assert all(r[6] > 0.579277 and r[7] > 0.807282 for r in rows if r[0] >= 0)

    def result(row):
        return dict(
            count=int(abs(row[0])) * len(chart["layers"]),
            center=float(row[2]),
            span=float(row[3]),
            consecutive=float(row[4]),
            gaps_below=dict(zip(("10", "64", "104"), map(float, row[5:]), strict=True)),
        )

    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        source_sha256=cert["source_sha256"],
        holders=len(chart["sites"]),
        registered=[result(row) for row in rows if row[0] >= 0],
        support=support(chart, cert),
        whole=[result(r) for r in rows if -steps <= r[0] < 0],
        free=[result([r[0] + steps, *r[1:]]) for r in rows if r[0] < -steps],
    )


if __name__ == "__main__":
    cli(read, __file__)
