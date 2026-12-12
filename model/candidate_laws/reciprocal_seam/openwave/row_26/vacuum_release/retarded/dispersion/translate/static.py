"""Measure the phase between rigid placements at five distances."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...clock_pair.shield import drive
from . import paths, parity

T = 2**20


def sources():
    stock = paths.shield()
    near = np.array([paths.CHARGE_THIRDS[stock[tuple(p)]] for p in drive.POINTS])
    words = np.tile(near, (4, 1))
    words[1, :4] = 1, -3, -3, 1
    words[2, :4] = 1, -3, 1, -3
    words[3, :4] = -3, 1, -3, 1
    return words


def survey(side):
    e, g = paths.mesh.grid(side)
    a, b, routes = parity.pairings()
    end, current = parity.trial(a, [(r, 1) for r in routes])
    assert end == b
    shifts = paths.curls(current)
    overlap = np.exp(
        -sum(
            q * w * g[tuple(np.subtract(x, y))]
            for x, q in shifts.items()
            for y, w in shifts.items()
        )
        / 2
    )
    words = sources()

    def energy(r):
        block = np.array(
            [
                [drive.potential(e, x, y + 3 * r * drive.U[1]) for y in drive.POINTS]
                for x in drive.POINTS
            ]
        )
        return words @ block @ words.T / 54

    isolated = np.diag(energy(0)) / 2
    np.testing.assert_allclose(isolated[2], isolated[3], rtol=0, atol=1e-13)
    results = {}
    for r in drive.RADII:
        slope = energy(r)[:, 0] - energy(r + 1)[:, 0]
        phase = T * slope
        assert abs(phase).max() < np.pi / 2
        results[str(r)] = dict(
            radians_per_count=slope.tolist(), parity=(overlap * np.sin(phase)).tolist()
        )
    return dict(isolated_phase_per_count=isolated.tolist(), readings=results)


def run():
    return dict(
        counts=T,
        source_orders=sources()[:, :4].tolist(),
        meshes={str(n): survey(n) for n in (384, 768, 1536)},
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = run()
    if p.parse_args().verify:
        old = json.loads(Path(__file__).with_name("static.json").read_text())
        assert (
            data["source_orders"] == old["source_orders"]
            and data["counts"] == old["counts"]
        )
        for n, rec in data["meshes"].items():
            ref = old["meshes"][n]
            np.testing.assert_allclose(
                rec["isolated_phase_per_count"],
                ref["isolated_phase_per_count"],
                rtol=0,
                atol=1e-13,
            )
            for r, record in rec["readings"].items():
                for key, atol in [("radians_per_count", 5e-15), ("parity", 5e-9)]:
                    np.testing.assert_allclose(
                        record[key], ref["readings"][r][key], rtol=0, atol=atol
                    )
        print(
            "Verified uninterrupted field waits and all 20 parity means on each of three meshes."
        )
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
