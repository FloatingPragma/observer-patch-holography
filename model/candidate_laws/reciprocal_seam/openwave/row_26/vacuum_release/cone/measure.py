"""Hexagonal release on a whole registered chart, a regulated cone and its long-wave limit."""

import argparse
from hashlib import sha256
import json
from math import pi, cosh, cos, exp, sin
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ....receipts import matches
from ..boundary import HEIGHT, KAPPA, TAGS, G, images
from ..measure import clean, collective
from ..sphere import SEED, Survey, Vacuum
from .lattice import compare, read, VERTICES, BEARINGS
from .histogram import release

HERE = Path(__file__).resolve().parent


def centre(s, vac, f):
    j, n = s.tri[f]
    pos = np.array([j / 2, n * HEIGHT])
    R = np.linalg.norm(pos)
    if R >= s.k / 2 or j in (-n, n):
        return
    owners = [u for u in s.faces if f in s.faces[u]]
    assert len(owners) == 6
    xy = (
        np.array([(s.coords[i][0] / 2, s.coords[i][1] * HEIGHT / 3) for i in owners])
        - pos
    )
    order = np.argmin(
        np.linalg.norm(xy[None, :, :] - VERTICES[:, None, :], axis=2), axis=1
    )
    assert np.allclose(xy[order], VERTICES)
    packet = [int(owners[i]) for i in order]
    kicks = []
    for k, u in enumerate(packet):
        v = packet[k - 1]
        # Edge from site k-1 to site k. Neighbour face at angle k*pi/3.
        shift = set(s.faces[u]).intersection(s.faces[v]) - {f}
        assert len(shift) == 1
        a, b = s.tri[shift.pop()]
        assert np.allclose(np.array((a / 2, b * HEIGHT)) - pos, BEARINGS[k])
        assert vac.graph.degree(u) == 3
        assert set(vac.graph[u]).intersection(packet) == {v, packet[(k + 1) % 6]}
        kicks.append(vac.kick(v, u))
    one = np.sum(np.square(kicks), axis=1)
    two = np.sum(np.square(kicks + np.roll(kicks, -1, axis=0)), axis=1)
    tags = compare(one, two, pos)
    return dict(
        face=f,
        center=pos.tolist(),
        radius=R,
        depth=n,
        packet=packet,
        costs_one=one.tolist(),
        costs_two=two.tolist(),
        tags=tags,
    )


def whole(level):
    s = Survey(level)
    vac = Vacuum(s.full)
    rows = [row for f in sorted(s.tri) if (row := centre(s, vac, f)) is not None]
    assert all(z["tags"][q]["inward"] > 0 for z in rows for q in ("1", "-3"))
    manifest = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    info = json.loads(manifest)
    assert info["release"] == "20261203-electric-seams-v1"
    entry = next(z for z in info["runs"] if z["level"] == level and z["seed"] == SEED)
    return dict(
        level=level,
        seed=SEED,
        poles=s.poles,
        manifest_sha256=sha256(manifest).hexdigest(),
        archive_sha256=entry["archive_sha256"],
        release=info["release"],
        readings=rows,
        traces=[
            release(s, vac, row) for row in rows if row["center"][0] == 0 and level == 4
        ],
    )


def factor(p):
    """Radial coefficient of the smooth cone image, 1 <= p < 2."""
    if p == 1:
        return 0.0
    assert 1 < p < 2

    def f(t):
        return (
            -p
            * sin(p * pi)
            / pi
            / (cosh(p * t) - cos(p * pi))
            * (9 + 6 * cosh(t))
            / cosh(t / 2)
        )

    value, error = quad(f, 0.0, 100.0, epsabs=1e-12, epsrel=1e-12)
    assert error < 1e-10
    return value


def limits():
    p = 6 / 5
    single, _, _, double, _ = images(576)[0]
    angular = factor(p)
    tags = {}
    for q in TAGS:
        alpha = q * q / (4 * KAPPA)
        tags[str(q)] = dict(
            inward=alpha * G * exp(-alpha * double) * angular / 192,
            mobility=exp(-alpha * single) / 6,
        )
    return dict(
        angular=angular, coefficient=tags, neutral_single_cloud=collective(tags)
    )


def run():
    return clean(
        dict(
            continuum=limits(),
            spheres=[whole(i) for i in (3, 4)],
            sectors=[
                dict(wall=L, fan=m, readings=read(m, L))
                for L in (20, 32, 48)
                for m in (5, 6)
            ],
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    output = run()
    if args.verify:
        assert matches(HERE / "measurements.json", output)
        print("Verified whole spheres, regulated cones and ideal analytic coefficient.")
    else:
        print(json.dumps(output, indent=2, allow_nan=False))
