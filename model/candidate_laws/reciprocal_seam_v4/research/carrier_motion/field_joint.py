"""Joint spatial coordinates from colour and two exterior writes. Test a later write."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import log, sqrt

import numpy as np

from . import dial_field, field_cross
from . import field_positions as f
from .registration import HERE, digest


def census(data):
    # Complete exterior census on the face window. More distant contacts
    # cannot respond at these three writes. Fix the positive orientation
    # by archive key only for the table of all possible receivers.
    r = data["cases"]["second"]
    g = r["guide"]
    neighbours = {a: row[:3] for a, *row in r["rows"]}
    faces = dial_field.rings(g, neighbours.__getitem__, data["depth"])
    edges = sorted({e for _, _, row in faces for e in row})
    C = [{} for _ in edges]
    for j, (_, _, row) in enumerate(faces):
        for e, v in row.items():
            C[edges.index(e)][j] = v
    start = []
    for a, b in pairwise(g):
        start.append((edges.index(tuple(sorted((a, b)))), 1 if a < b else -1))
    source = [{j: s * v for j, v in C[i].items()} for i, s in start]
    assert source[1] == source[2]
    history = np.zeros((3, len(C), 4), object)
    # Eliminate the magnetic variable to get the second-order recurrence.
    for leg, (i, s) in enumerate(start):
        now = [F(0)] * len(C)
        now[i] = F(s)
        old = now
        for w in range(3):
            flux = [F(0)] * len(faces)
            for a, bound in zip(now, C, strict=True):
                if a:
                    for j, sign in bound.items():
                        flux[j] += sign * a / (9 * faces[j][1])
            new = [
                2 * a - b - sum(v * flux[j] for j, v in row.items())
                for a, b, row in zip(now, old, C, strict=True)
            ]
            history[w, :, leg] = new
            old, now = now, new
    all_out = [i for i, e in enumerate(edges) if set(g).isdisjoint(e)]
    good = []
    for step in history[:2]:
        choices = []
        for i in all_out:
            if any(step[i]) and len(set(f.LOAD @ step[i])) == 20:
                choices.append(i)
        good.append(choices)
    assert list(map(len, good)) == [0, 4]
    out = []
    for i in good[1]:
        x, y, z = history[:, i]
        assert x[0] and (x == x[0]).all()
        ratio = y / x
        height = ratio - sum(ratio) / 4
        assert (height == np.array([1, -1, -1, 1]) * F(1, 18)).all()
        sums = [
            (v * k).tolist() for v, k in zip((x, y, z), (18, 162, 2916), strict=True)
        ]
        assert all(a.denominator == 1 for row in sums for a in row)
        out.append(
            {
                "edge": edges[i],
                "units": [list(map(int, v)) for v in sums],
                "late_contrast_2916": int(sums[2][0] - sums[2][3]),
            }
        )
    assert sorted(abs(r["late_contrast_2916"]) for r in out) == [0, 0, 4, 4]
    return {
        "exterior": len(all_out),
        "single_write_resolving": list(map(len, good)),
        "isolated_transfers": source,
        "resolving": out,
    }


def decode(survey, late, blank, den, home):
    # Each home calibrates its own sign and gain. No field graph needed.
    cal = np.array(late["pilots_AB_BC_DE"]).T
    first, second, third = [
        f.lattice(x, den, k) for x, k in zip(cal, (18, 162, 2916), strict=True)
    ]
    assert (cal[:, 1] == late["held_CD"]).all()
    U = np.asarray(survey["calibrated"]["steps"])
    np.testing.assert_allclose(U[[0, 1]], U[[2, 3]], atol=1e-13)
    np.testing.assert_allclose(U[0] @ U[1], 1 / sqrt(5), atol=1e-13)
    assert abs(first[0]) == 1 and (first == first[0]).all()
    ratio = second[[0, 1, 1, 2]] / (9 * first[0])
    depth = ratio - ratio.mean()
    np.testing.assert_allclose(depth, np.array([1, -1, -1, 1]) / 18, atol=1e-14)
    X = (1 - f.PREFIX) @ np.column_stack((U, depth))
    D = np.sum((X[None, :] - X[:, None]) ** 2, axis=-1)
    # Four common sites ABCD fix the change of frame. E is held back.
    pos = f.frame(D, [0, 1, 2, 3] if home == "P" else [4, 3, 1, 2])
    # The planar axis s and the transverse split h come from the colour chart.
    # w is 1 on the three interior sites. Do not substitute a mean into s^2.
    s = np.rint(X[:, :-1] @ (U[0] + U[1]) / (1 + 1 / sqrt(5))).astype(int)
    h = np.rint(X[:, :-1] @ (U[0] - U[1]) / (1 - 1 / sqrt(5))).astype(int)
    w = (s * (4 - s) + h) // 4
    z = np.rint(X[:, -1] * 18).astype(int)
    assert s.tolist() == [0, 1, 2, 3, 4] and h.tolist() == [0, 1, 0, 1, 0]
    assert z.tolist() == [0, 1, 0, -1, 0] and w.tolist() == [0, 1, 1, 1, 0]

    planar_z = h * (2 - s)
    assert np.array_equal(z, planar_z)

    def score(weights):
        # Expand any exterior transfer a,b,b,c on these readings.
        a, b, c = weights
        potential = (a + 2 * b + c) * s + (a - 2 * b + c) * planar_z + 2 * (a - c) * w
        assert np.all(potential % 4 == 0)
        potential = potential // 4
        order = potential[f.PAIRS[:, 0]] + 4 * potential[f.PAIRS[:, 1]]
        return order - order[f.PLACES.index("BC")]

    codes = score(second)
    assert np.array_equal((f.LOAD - blank) @ second[[0, 1, 1, 2]], codes)
    observed = sorted(late["held"])
    actual = np.array(observed).T
    pred = np.array([codes, score(third)])[:, np.argsort(codes)]
    assert np.array_equal(
        pred,
        np.array(
            [f.lattice(x, den, k) for x, k in zip(actual, (162, 2916), strict=True)]
        ),
    )
    assert np.linalg.matrix_rank(np.column_stack([U, depth, third[[0, 1, 1, 2]]])) == (
        4 if home == "P" else 3
    )
    return {
        "coordinates": pos.tolist(),
        "squared_ranges": D.tolist(),
        "height_18": z.tolist(),
        "planar_product_18": planar_z.tolist(),
        "late_2916": third.tolist(),
        "late_rank": 4 if third[0] != third[2] else 3,
        "tests": len(observed),
        "max_late_residual": float(np.max(abs(pred[1] / 2916 - actual[1] / den))),
    }


def make():
    names = [
        "strand_chart",
        "strand_signs",
        "strand_late",
        "native_echo",
        "field_positions",
        "strand_cross",
    ]
    files = [HERE / (n + ".json") for n in names]
    chart, signs, late, pilot, ruler, run = [json.loads(s.read_bytes()) for s in files]
    assert late["chart"] == signs["chart"] == run["chart"] == digest(files[0])
    report = census(chart)
    colour = pilot["trials"]["changed"]
    assert chart["cases"]["second"]["guide"] == colour["guide"] == ruler["guide"]
    panels = {}
    data = []
    for h, end in zip(f.ROLES, ("A", "E"), strict=True):
        p = decode(
            colour["readings"][end],
            late["panels"][h],
            np.array(signs["baseline"]),
            late["bins"],
            h,
        )
        panels[h] = p
        data.append(field_cross.decode(signs, h, run, end=3))
    X, Y = [np.array(v["coordinates"]) for v in panels.values()]
    R = np.linalg.solve((X - X[0])[1:4], (Y - Y[0])[1:4])
    b = Y[0] - X[0] @ R
    np.testing.assert_allclose(R.T @ R, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(X @ R + b, Y, atol=1e-12)
    times = np.array(ruler["matching"]["times"])
    gaps = times[1:] - times[:-1, ::-1]
    for h, k in zip(f.ROLES, (X, Y), strict=True):
        dis = np.diff(k[[2, 0, 1, 3]], axis=0)
        d = abs(np.linalg.det(dis))
        assert abs(d**2 - 4 / 405) < 1e-12
        assert abs(np.linalg.det(np.diff(k[[2, 0, 1, 4]], axis=0))) < 1e-12
        panels[h].update(
            CABD_volume=float(d / 6),
            CABD_velocities=(dis / gaps.mean(1)[:, None]).tolist(),
            speed_bounds=(
                np.linalg.norm(dis, axis=1)[:, None] / gaps[:, ::-1]
            ).tolist(),
            velocity_det_lower=float(d / gaps[:, 1].prod()),
        )
    np.testing.assert_allclose(
        np.array(panels["P"]["CABD_velocities"]) @ R,
        panels["Q"]["CABD_velocities"],
        atol=1e-12,
    )
    n = run["trials"]
    eps = sqrt(log(2 * 2 / 0.001) / (2 * n)) + 1e-10
    events = {}
    for t in "45":
        key = t + "_CAB"
        y = data[0][key]["111"]
        np.testing.assert_array_equal(y, data[1][key]["111"])
        assert data[0][key]["110"].sum() == 0
        events[t] = {
            "shots": int(y.sum()),
            "rate": float(y.sum() / n),
            "lower": float(y.sum() / n - eps),
        }
    return {
        "source": ruler["source"],
        "guide": ruler["guide"],
        "inputs": {p.name: digest(p) for p in files},
        "scope": "2a to 2b. Early signed response plus trit bearings, after matching teams and preparations. Relative unit one is illustrative. The next write tests affine sufficiency.",
        "signed_census": report,
        "panels": panels,
        "rotation_or_reflection": R.tolist(),
        "translation": b.tolist(),
        "held_E_residual": float(np.linalg.norm(X[4] @ R + b - Y[4])),
        "trials": n,
        "sampling_failure": 0.001,
        "CABD": events,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
