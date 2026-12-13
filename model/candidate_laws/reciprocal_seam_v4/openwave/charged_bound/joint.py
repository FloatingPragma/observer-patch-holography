"""Reconstruct the compact quartet probability with swap signs on its moving edges."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from . import bound as b

A = 2 * b.RATE * b.DEN
HERE = Path(__file__).parent


def gates(space, layer, width):
    """Rows are the outside representative of each mobile boundary case.

    Include every interior orientation separately. The sign tests sum over
    those rows without resolving the left/right alternative being tested.
    """
    distance = space.x[3] - space.x[0]
    x = space.x[:, (distance == width) | (distance == width + 1)]
    active = np.zeros(space.hi + 2, dtype=bool)
    active[[j for j in layer if space.lo <= j < space.hi]] = True
    can_l = active[x[0]] & (x[1] > x[0] + 1)
    can_r = active[x[3] - 1] & (x[2] + 1 < x[3])
    outer = ~active[x[0] - 1] & ~active[x[3]]
    near = x[3] - x[0] == width
    dx = np.array([1, 0, 0, 0], dtype=np.int32)[:, None]
    dy = np.array([0, 0, 0, -1], dtype=np.int32)[:, None]

    def rows(take, *shifts):
        y = x[:, outer & take] - space.lo
        return tuple(b.indices(y + d) for d in shifts)

    return (
        rows(near & can_l & ~can_r, 0, dx),
        rows(near & can_r & ~can_l, 0, dy),
        rows(near & can_l & can_r, 0, dx, dy, dx + dy),  # OR
        rows(~near & can_l & can_r, 0, dx, dy, dx + dy),  # AND
    )


def readings(v, groups):
    """Three weighted sign readings. Columns represent independent launches."""
    left, right, union, both = groups
    wl = np.array([1 / 9, 1, 1, 1])[:, None]
    wr = wl[::-1]

    def odd(z, w):
        return (abs(z) ** 2 * w).sum(axis=(0, 1)) / 2

    L = odd(v[left[0]] - v[left[1]], wl)
    R = odd(v[right[0]] - v[right[1]], wr)
    pair = np.zeros_like(L)
    for direction, (oo, io, oi, ii) in ((1, union), (-1, both)):
        a, b, c, d = v[oo], v[io], v[oi], v[ii]
        L += odd(a - b if direction == 1 else c - d, wl)
        R += odd(a - c if direction == 1 else b - d, wr)
        pair += direction * odd(a - b - c + d, wl * wr) / 2
    return np.stack((L, R, pair), axis=1)


def apply(v, space, plan, phase, sign, lo, hi):
    # Restrict the calculation to the output cone of this matching.
    reach = comb(hi - space.lo + 1, 4)
    local = []
    for i, j, u in plan:
        end = i.searchsorted(reach)
        keep = space.x[0, i[:end]] >= lo
        local.append((i[:end][keep], j[:end][keep] if np.ndim(j) else j, u))
    b.step(v[:reach], local, phase[:reach], sign)


def decode(launch, pre, post):
    diff = np.asarray(post) - np.asarray(pre)
    d1 = A * diff[:, :2].sum(axis=1)
    d2 = A**2 * diff[:, 2]
    return launch + np.cumsum(d1 + d2), launch + np.cumsum(d1)


def contrast(data, layer):
    """Two equally weighted phase mixtures on the first matched contacts."""
    from scipy.linalg import expm

    assert sorted(i for i in layer if 1016 <= i <= 1024) == [1017, 1019, 1023]
    # Outside, inside on each edge. Other terms contribute a common phase.
    X = np.array([[0, 1], [1, 0]])
    u = expm(-1j * (b.RATE * (np.eye(2) - X) + np.diag([1 / b.DEN, 0])))
    c = (u.conj().T @ X @ u)[0, 1]
    z = 1j * c.conjugate() / abs(c)
    records = {}
    for sign, key in ((1, "parallel"), (-1, "opposite")):

        def bank(t):
            # Each column is a product. Retain both mixture components.
            left = t @ np.array([[1, 1], [z, -z]]) / np.sqrt(2)
            right = t @ np.array([[1, 1], [sign * z, -sign * z]]) / np.sqrt(2)

            def measure(a):
                return np.stack([abs(a[0]) ** 2, abs(a[0] - a[1]) ** 2 / 2])

            return (measure(left) @ measure(right).T / 2).tolist()

        start = bank(np.eye(2))
        end = bank(u)
        pre = [start[1][0], start[0][1], start[1][1]]
        post = [end[1][0], end[0][1], end[1][1]]
        pred = decode(1 - start[0][0], [pre], [post])[0][0]
        assert abs(pred - (1 - end[0][0])) < 2e-11
        records[key] = dict(before=start, after=end, prediction=float(pred))
    return dict(
        indices=list(range(1017, 1025)),
        source_offsets=data["source_offsets"][1017:1025],
        phase_real_imag=[float(z.real), float(z.imag)],
        settings=["outer", "odd"],
        records=records,
    )


def run():
    data, _, layers, _ = b.setup()
    raw = (HERE / "bound.json").read_bytes()
    archive = json.loads(raw)
    assert archive["guide_sha256"] == b.GUIDE_SHA
    assert archive["manifest_sha256"] == data["manifest_sha256"]
    study = archive["trials"][1]
    assert study["width"] == 13 and len(layers) == 7
    launch = b.Space(b.CENTER - 6, b.CENTER + 6)
    ground, _ = launch.ground(7, 1)
    space = b.Space(*b.cone(launch.lo, launch.hi, layers * 12))
    assert [space.lo, space.hi] == study["cone"]
    plans = b.layers_for(space, layers)
    phase = np.exp(-1j * space.cost / b.DEN)
    instruments = [gates(space, layer, 7) for layer in layers]
    ix = b.indices(launch.x - space.lo)
    close = space.x[3] - space.x[0] < 7
    trials = {}
    for label, sign, kicks in (("1", 1, [1, 3]), ("reversed", -1, [1])):
        v = np.zeros((space.size, 4, len(kicks)), complex)
        k = np.array(b.KICKS)[kicks]
        v[ix] = ground[:, :, None] * np.exp(
            1j * (launch.x - b.CENTER).sum(axis=0)[:, None, None] * k
        )

        def direct():
            return (abs(v[close]) ** 2).sum(axis=(0, 1))

        lo, hi = launch.lo, launch.hi
        probes = [direct()]
        start = []
        stop = []
        for n in range(84):
            j = n % 7
            lo, hi = b.cone(lo, hi, [layers[j]])
            start.append(readings(v, instruments[j]))
            apply(v, space, plans[j], phase, sign, lo, hi)
            stop.append(readings(v, instruments[j]))
            probes.append(direct())
        for i, kick in enumerate(kicks):
            pre = np.array(start)[:, i, :]
            post = np.array(stop)[:, i, :]
            p = np.array(probes)[:, i]
            inferred, partial = decode(p[0], pre, post)
            ref = [q["all_seven"][kick] for q in study["studies"][label]["series"]]
            np.testing.assert_allclose(p[::7], ref, atol=2e-11, rtol=0)
            np.testing.assert_allclose(inferred, p[1:], atol=2e-10, rtol=0)
            name = (
                "alternating" if sign < 0 else ("rapid" if kick == 3 else "symmetric")
            )
            trials[name] = dict(
                launch=float(p[0]),
                kick=float(k[i]),
                before=pre.tolist(),
                after=post.tolist(),
                minimum=float(inferred.min()),
                minimum_count=int(np.argmin(inferred) + 1),
                final=float(inferred[-1]),
                without_pair_final=float(partial[-1]),
                largest_pair_correction=float(np.max(abs(partial - inferred))),
                direct=p[1:].tolist(),
            )
    return dict(
        manifest_sha256=data["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        launch_receipt_sha256=sha256(raw).hexdigest(),
        control=contrast(data, layers[0]),
        indices=[space.lo, space.hi],
        width=7,
        columns=["left", "right", "joint_OR_minus_AND"],
        trials=trials,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = run()
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(out.read_bytes()))
    for name, t in result["trials"].items():
        print(name, {k: v for k, v in t.items() if not isinstance(v, list)})
