"""Compare two pointwise sky encodings of the same addressed screen."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from mpmath import mp
import numpy as np

from model import cosmology
from ....simpler_route.isolated_owner import replay as isolation
from .. import read as reports

HERE = Path(__file__).resolve().parent
LEVEL = cosmology.COSMOLOGICAL_CARRIER.level
COUNT = 20 * 4**LEVEL
BASE = 56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529355951472640
# Collider board, root face 1 has oriented vertices (0,5,1).
assert BASE // 4**LEVEL == 1 and COUNT == cosmology.COSMOLOGICAL_CARRIER.cells


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def unit(x):
    return x / mp.norm(x)


def roots():
    h = (1 + mp.sqrt(5)) / 2
    return [unit(mp.matrix(v)) for v in [(-1, h, 0), (0, 1, h), (1, h, 0)]]


def descend(track, vertices, geodesic):
    a, b, c = vertices
    for d in track:

        def mid(p, q):
            return unit(p + q) if geodesic else (p + q) / 2

        u, v, w = mid(a, b), mid(b, c), mid(c, a)
        a, b, c = ((a, u, w), (b, v, u), (c, w, v), (u, v, w))[d]
    return a, b, c


def track(key):
    address = BASE + key
    assert address // 4**LEVEL == 1
    return [(address >> (2 * i)) & 3 for i in range(LEVEL - 1, -1, -1)]


def omega(tri):
    a, b, c = tri
    return 2 * mp.atan2(
        mp.det(mp.matrix([list(a), list(b), list(c)])),
        1 + dot(a, b) + dot(a, c) + dot(b, c),
    )


def balanced(weights):
    """Map barycentric coordinates to one of three equal-area spherical fans."""
    v = roots()
    w = unit(sum(v[1:], v[0]))
    i = min(range(3), key=weights.__getitem__)
    j, k = (i + 1) % 3, (i + 2) % 3
    t = 1 - 3 * weights[i]
    if abs(t) < mp.eps * 10:
        return w
    s = (weights[k] - weights[i]) / t
    q = unit(v[j] + v[k])
    a = dot(q, w)
    x, y = unit(q - a * w), unit(v[k] - v[j])

    def H(z):
        return z - mp.asin(a * mp.sin(z))

    alpha = mp.pi / 3
    assert abs(H(alpha) - mp.pi / 30) < 100 * mp.eps
    target = (2 * s - 1) * mp.pi / 30
    theta = mp.findroot(lambda z: H(z) - target, (2 * s - 1) * alpha, solver="newton")
    assert abs(theta) <= alpha + mp.eps * 100 and abs(H(theta) - target) < mp.eps * 100
    c = mp.cos(theta)
    edge = a * c / mp.sqrt(1 - a * a * (1 - c * c))
    r = 1 - t * t * (1 - edge)
    return r * w + mp.sqrt(1 - r * r) * (c * x + mp.sin(theta) * y)


def point(key):
    path = track(key)
    tri = descend(path, roots(), True)
    regular = descend(path, [mp.eye(3)[:, i] for i in range(3)], False)
    bary = sum(regular[1:], regular[0]) / 3
    return unit(sum(tri[1:], tri[0])), balanced(bary), omega(tri) * COUNT / (4 * mp.pi)


def check_geometry():
    tri = roots()
    c = 1 / mp.sqrt(5)
    assert abs(omega(tri) - mp.pi / 5) < 100 * mp.eps
    assert all(abs(dot(tri[i], tri[(i + 1) % 3]) - c) < 100 * mp.eps for i in range(3))
    center = omega(descend([3], tri, True))
    assert abs(center - (3 * mp.acos(c) - mp.pi)) < 100 * mp.eps
    assert center > mp.pi / 20
    for i in range(3):
        w = mp.eye(3)[:, i]
        assert mp.norm(balanced(w) - tri[i]) < 100 * mp.eps
        q = mp.eye(3)[:, (i + 1) % 3]
        assert (
            mp.norm(balanced((w + q) / 2) - unit(tri[i] + tri[(i + 1) % 3]))
            < 100 * mp.eps
        )
    return center / (mp.pi / 20)


def angular(keys, precision):
    with mp.workdps(precision):
        central = check_geometry()

        def digits(t):
            return mp.nstr(t, 20)

        raw = [point(x) for x in keys]
        home = raw[1]
        return dict(
            first_central_child_over_equal=digits(central),
            equal_solid_angle=digits(4 * mp.pi / COUNT),
            rows=[
                dict(
                    offset=key,
                    midpoint_direction=list(map(digits, m)),
                    balanced_direction=list(map(digits, b)),
                    midpoint_area_over_equal=digits(r),
                    to_home_midpoint_chord=digits(mp.norm(m - home[0])),
                    to_home_balanced_chord=digits(mp.norm(b - home[1])),
                )
                for key, (m, b, r) in zip(keys, raw, strict=True)
            ],
        )


def trial(axis):
    """Partner rotates and swaps into its fresh probe. Read the two home tables."""
    ball = reports.ball
    n = np.array(axis, float)
    assert abs(n @ n - 1) < 1e-13
    observable = sum(x * z for x, z in zip(n, ball.PAULI, strict=True))
    # Choose a partner frame whose first sharp outcome has home direction n.
    _, basis = np.linalg.eigh(observable)
    change = np.sqrt(2) * reports.START.conj().T @ basis[:, ::-1]
    g, h = reports.visit(reports.START, np.pi, change)
    a, b = ball.marginal(g), ball.marginal(h)
    np.testing.assert_allclose(a, (reports.UNIT + observable) / 4, atol=1e-13, rtol=0)
    np.testing.assert_allclose(a + b, reports.UNIT / 2, atol=1e-13, rtol=0)
    # Park k in the ray at vertex 0. Compare k,a by their odd projector.
    ref = np.array(list(roots()[0]), float)
    state = (
        reports.UNIT + sum(x * z for x, z in zip(ref, ball.PAULI, strict=True))
    ) / 2
    odd = (np.eye(4) - ball.swap()) / 2

    def joint(rho):
        return np.trace(odd @ np.kron(state, rho)).real

    assert (
        abs(joint(a) - (1 - ref @ n) / 8) < 1e-13
        and abs(joint(a) + joint(b) - 0.25) < 1e-13
    )
    return dict(
        retained=reports.report(g),
        other=reports.report(h),
        odd_and_retained=reports.rnd(joint(a)),
        odd_and_other=reports.rnd(joint(b)),
    )


def record(root=None):
    src = reports.channel.panel(root)
    keys = src["sites"]
    assert keys[1] == isolation.RECEIVER and src["manifests"] == isolation.RUNS
    witness = json.loads((isolation.HERE / "isolated-owner.json").read_bytes())
    if root:
        assert isolation.report(root) == witness
    for name, digest in isolation.RUNS.items():
        if root:
            path = root / name
            raw = (path / "material/geometry.json").read_bytes()
            assert (
                sha256(raw).hexdigest()
                == json.loads((path / "manifest.json").read_bytes())["files"][
                    name + "/material/geometry.json"
                ]["sha256"]
            )
            geom = json.loads(raw)
            assert (
                int(geom["address_base"]) == BASE
                and int(geom["center"]) == BASE + keys[1]
                and geom["level"] == LEVEL
            )
        rec = witness["runs"][name]
        assert rec["manifest_sha256"] == digest
        assert sorted(e["slot"] for e in rec["edges"]) == [0, 1, 2]
        assert all(e["endpoint_decisions"] == [3, 3] for e in rec["edges"])
    assert witness["unreachable_origin_key"] == isolation.ORIGIN
    data = angular(keys + [isolation.ORIGIN], 170)
    assert data == angular(keys + [isolation.ORIGIN], 215)
    home = data["rows"][1]
    trials = {
        name: trial(home[name + "_direction"]) for name in ("midpoint", "balanced")
    }
    vectors = [q["retained"]["v"] for q in trials.values()]
    difference = np.abs(np.subtract(*vectors))
    axis = int(np.argmax(difference))
    assert difference[axis] > 0.0009
    contrast = (
        trials["midpoint"]["odd_and_retained"] - trials["balanced"]["odd_and_retained"]
    )
    assert contrast > 0.00023
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        ports=src["ports"],
        address_base=str(BASE),
        sites=keys,
        isolated=isolation.ORIGIN,
        cells=str(COUNT),
        **data,
        home_trials=trials,
        odd_contrast=reports.rnd(contrast),
        largest_joint_sign_difference=reports.rnd(difference[axis]),
        axis="XYZ"[axis],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = record(args.mounted)
    path = HERE / "record.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    assert json.loads(path.read_bytes()) == receipt
    print("Verified 202 refinements and both colour encodings.")
