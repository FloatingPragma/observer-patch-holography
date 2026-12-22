"""Conditional action calibration from the receiver's first two active labels."""

from math import log, sqrt, pi
from pathlib import Path
import json
import sys
import numpy as np
from scipy.stats import chi2

from ...chime import ports
from ...unison_loom import connection, reader
from ...unison_spindle import spacing
from ...unison_weave.law import setup
from . import read, settle as s


def calibrated(info, tape):
    mesh = reader.layout(info)
    first = s.sphere._codes(info).reshape(mesh.n, -1, 3)[:, 0].astype(int)
    left = first[mesh.pair[:, 0], mesh.slot[:, 0]]
    gain = left // 3 % 3 - left // 27
    z = (tape["lo"][0] - tape["hi"][0]) / sqrt(12)
    pulse = reader.pulses(ports.H[mesh.port], z)
    _, force = reader.loops_and_gradient(mesh, pulse)
    winding = np.zeros(mesh.corners, int)
    for corners, ids, rev in mesh.rings:
        winding[corners] = np.sum(gain[ids] * np.where(rev, -1, 1), 1)
    return mesh, gain, pulse, force, winding


def independent(info, tape):
    mesh = connection.Mesh(info)
    p = setup(info)[-1]
    z = np.expm1(1j * (tape["lo"][0] - tape["hi"][0]) / sqrt(12))[:, None, None]
    u = np.eye(5) + z * ports.P[p] + z.conj() * ports.Q[p]
    higher = mesh.ends[:, 1]
    slot = (tape["lab"][0, higher] == mesh.ends[:, 0, None]).argmax(1)
    records = s.sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    right = records[higher, 0, slot].astype(int)
    j = right // 27 - right // 3 % 3
    alt, _ = mesh.step(u, np.zeros_like(u), j)
    return j, connection.channels(mesh.loops(alt))


def estimate(info, tape, threshold=300):
    mesh, gain, pulse, force, winding = calibrated(info, tape)
    keep = winding == 0
    if not np.any(keep):
        raise ValueError("no unaffected loops")
    alt, other = independent(info, tape)
    np.testing.assert_array_equal(gain, alt)
    main = reader.loops_and_gradient(
        mesh, pulse @ reader.drift(gain[:, None, None] * reader.Y - reader.H * force)
    )[0]
    direct = float(np.max(abs(main - other)))
    if not direct < 1e-10:
        raise ArithmeticError("calibrations differ")
    grid = np.linspace(0, 2 / 3, 865)
    ref = 144
    if abs(grid[ref] - 1 / 9) > 1e-15:
        raise ValueError("incorrect reference cell")
    reads = tape["rate"][1]
    scores = np.zeros(len(grid))
    limit = 0.0
    for size, harmonic, y, u, speed in spacing.curves(
        mesh, pulse, force, winding, reads, grid
    ):
        if np.any(harmonic[keep]):
            raise ValueError("nonzero circulation")
        k = 0 if size == 3 else 2
        np.testing.assert_allclose(
            u[ref, keep], (main[:, k] + 1j * main[:, k + 1])[keep], atol=1e-10, rtol=0
        )
        scores += np.sum(abs(u[:, keep] - y[None, keep]) ** 2, axis=1) / 6
        limit += float(np.sum(((size * abs(y) + 2 * size**2) * speed**2 / 3)[keep]))
    error = limit * (grid[1] - grid[0]) ** 2 / 8 + 1e-5
    advantage = np.minimum(scores[1:], scores[:-1]) - scores[ref] - error
    alive = advantage <= log(threshold)
    indices = np.flatnonzero(alive)
    lo, hi = float(grid[indices[0]]), float(grid[indices[-1] + 1])
    n = int(keep.sum())
    return dict(
        corners=n,
        product_range=[lo, hi],
        reference_chi2=float(2 * scores[ref]),
        degrees=4 * n,
        upper_tail=float(chi2.sf(2 * scores[ref], 4 * n)),
        min_log_excluded=float(advantage[~alive].min()) if not np.all(alive) else None,
        allowance=error,
        direct_error=direct,
        runs=int(np.count_nonzero(alive & ~np.r_[False, alive[:-1]])),
        radius_floor=sqrt(3 * sqrt(3) * mesh.n / (16 * pi) * 2 / (9 * hi)),
    )


def report(root):
    if s.digest(root / "manifest.json") != s.digest(s.HERE / "manifest.json"):
        raise ValueError("different corpus")
    return {
        str(level): estimate(*read.check(f"L{level}-11", root)[1:])
        for level in (1, 2, 3)
    }


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
