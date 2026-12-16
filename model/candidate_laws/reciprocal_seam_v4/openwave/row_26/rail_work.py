"""Booked work from two external electric answers on a calibrated finite set."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.distance import pdist

from ..row_27 import rail_match as rm

OUT = Path(__file__).with_suffix(".json")
COLLIDER = "07afbe5c71039a01089b0305d7dd1dbdc6a03d4cfc5a8a652adb84460fe3ff49"
BC = 2


def charges():
    a = np.zeros((1320, 11), dtype=np.int64)
    i = 0
    for h in range(11):
        for p in combinations([j for j in range(11) if j != h], 3):
            a[i, h] = -3
            a[i, list(p)] = 1
            i += 1
    assert i == len(a)
    return a


def survey():
    return json.loads(rm.FACES.read_text()), json.loads(rm.OUT.read_text())


def launch(faces, data):
    labels = [faces["homes"][k] for k in rm.NAMES]
    ix = rm.indices(faces)
    rows = {k: row[:3] for k, *row in data["local_rows"]}
    a = np.array(faces["areas"], dtype=np.int64)
    c = np.zeros((10, len(a)), dtype=np.int64)
    paths = np.zeros((11, 10), dtype=np.int64)
    for j, (m, n, *_) in enumerate(data["edges"]):
        u, v = labels[m], labels[n]
        c[j, ix[u, rows[u].index(v)]] = 1
        c[j, ix[v, rows[v].index(u)]] = -1
        paths[n] = paths[m]
        paths[n, j] = -1
    assert data["edges"][BC][:2] == [2, 3]
    assert np.array_equal(
        c[[1, BC, 4]][:, [6, 3, 7, 8]], [[1, -1, 0, 0], [1, 0, -1, 0], [1, 0, 0, -1]]
    )
    assert np.array_equal(a[[6, 3, 7, 8]], [2, 1, 1, 1])
    assert not c[:, 2 % a != 0].any()
    return paths, c, a


def price(q, faces, data):
    """One free step, then BC. Entries w are in units of chi/18."""
    paths, c, a = launch(faces, data)
    e = q @ paths
    initial = e[:, BC]
    change = -(e @ c) @ ((2 // a) * c[BC])  # 18 times the first free electric increment
    delta = q[:, 3] - q[:, 2]
    work = delta * (18 * (2 * initial + delta) + change)
    return initial, change, delta, work


def signals(faces, data):
    for name, _, _, _, held in rm.forecast(faces, data):
        # Use the independent face calculation and require agreement with
        # the electric registration. All three writes lie on the 1/1458 grid.
        base = np.rint(1458 * held).astype(np.int64)
        assert np.max(abs(1458 * held - base)) < 1e-9
        assert np.array_equal(
            np.rint(base * 1e6 / 1458).astype(int), data["panels"][name]["held"]
        )
        pulse = base[2, :2] - base[3, :2]
        active = base.copy()
        active[2, 1:] -= pulse
        active[3, 1:] += pulse
        yield name, base, active


def confirm(path):
    faces, data = survey()
    assert sha256(path.read_bytes()).hexdigest() == COLLIDER
    ldc = json.loads(path.read_text())
    assert ldc["manifest_sha256"] == faces["runs"]["level202-r3000"]
    assert ldc["signals"] == data["rail_sha256"]
    assert ldc["guide"] == [faces["homes"][s] for s in rm.NAMES]
    for name, passive, active in signals(faces, data):
        assert ldc["taps"][name] == data["panels"][name]["tap"]
        for k, v in [("passive", passive), ("active", active)]:
            assert np.array_equal(1458 * np.array(ldc[k][name])[:, :3], ldc["unit"] * v)


def groups(x, w):
    distinct, idx = np.unique(x, axis=0, return_inverse=True)
    idx = idx.reshape(-1)
    lo = np.full(len(distinct), 1000)
    hi = -lo
    np.minimum.at(lo, idx, w)
    np.maximum.at(hi, idx, w)
    return [len(distinct), int((lo != hi).sum())]


def margin(x, w):
    d = pdist(x, metric="chebyshev")
    return int(d[pdist(w[:, None]) > 0].min())


def table():
    faces, data = survey()
    q = charges()
    _, _, delta, w = price(q, faces, data)
    y = next(active for name, _, active in signals(faces, data) if name == "Q")
    x = q @ y[:, 1:]
    assert margin(x, w) == 13 and margin(x, delta) == 27
    assert groups(x, delta) == [1135, 0]
    return x, delta, w


def decode(x, y):
    """Q's writes two and three, in raw electric units. Require the calibrated launch."""
    points, d, w = table()
    distance = np.max(abs(points - 1458 * np.array([x, y])), axis=1)
    idx = np.flatnonzero(distance < 6.5)
    if not len(idx) or len(set(zip(d[idx], w[idx], strict=True))) != 1:
        raise ValueError("uncertified Q readings")
    return int(d[idx[0]]), int(w[idx[0]])


def shared(e0, f6, f7, on, off):
    """Work in units chi/18, paired trials and f = -3 times the integrated magnetic reading."""
    delta = -18 * (on - off)
    return delta * (36 * e0 - f6 + 2 * f7 + 18 * delta)


def report():
    faces, data = survey()
    q = charges()
    e, de, d, w = price(q, faces, data)
    panels = {}
    for name, base, active in signals(faces, data):
        x = q @ active
        panels[name] = dict(
            active=active.tolist(),
            passive_classes_and_conflicts=groups(q @ base, w),
            active_classes_and_conflicts=groups(x, w),
            by_write={str(c + 1): groups(x[:, [c]], w) for c in range(3)},
            two_and_three=groups(x[:, 1:], w),
        )
    x, delta, work = table()
    assert np.array_equal(d, delta) and np.array_equal(w, work)
    assert np.array_equal(x, q @ np.array(panels["Q"]["active"])[:, 1:])
    qd = np.column_stack([d, x[:, 0]])
    assert groups(qd, w) == [495, 0]
    assert np.all(x[:, 0] % 9 == 0)

    paths, c, _ = launch(faces, data)
    assert faces["faces"]["J"][0] == 6 and faces["faces"]["L"][1] == 7
    f6, f7 = (q @ paths @ c)[:, [6, 7]].T
    base = next(b for n, b, _ in signals(faces, data) if n == "Q")
    diff = x[:, 0] - q @ base[:, 1]
    assert np.array_equal(diff, -81 * d)
    # Integer units throughout, including the paired Q reading.
    assert np.array_equal(d * (36 * e - f6 + 2 * f7 + 18 * d), w)

    def case(i):
        return dict(
            q=q[i].tolist(),
            Q=x[i].tolist(),
            current=int(d[i]),
            bc_initial=int(e[i]),
            JL=[int(f6[i]), int(f7[i])],
            bc_first_increment_times_18=int(de[i]),
            work=int(w[i]),
        )

    same = np.flatnonzero(d == 1)
    out = dict(
        release=faces["release"],
        manifest=faces["runs"]["level202-r3000"],
        order=rm.NAMES,
        guide=[faces["homes"][s] for s in rm.NAMES],
        taps={s: v["tap"] for s, v in data["panels"].items()},
        pilot_sha256=sha256(rm.OUT.read_bytes()).hexdigest(),
        collider_sha256=COLLIDER,
        electric_denominator=1458,
        work_denominator=1944,
        classes=len(set(w)),
        current_and_second=groups(qd, w),
        gap=margin(x, w),
        current_gap=margin(x, d),
        face_teams=dict(J=[faces["homes"]["J"], 0, 6], L=[faces["homes"]["L"], 1, 7]),
        without_J=groups(np.column_stack([e, d, f7]), w),
        without_L=groups(np.column_stack([e, d, f6]), w),
        panels=panels,
        missing_cross_term=int(np.sum(d * de != 0)),
        same_current_prices=len(set(w[same])),
        same_current=[case(same[w[same].argmin()]), case(same[w[same].argmax()])],
        same_price=[case(np.flatnonzero((w == 12) & (d == s))[0]) for s in (-4, 1)],
        extremes=[case(w.argmin()), case(w.argmax())],
    )
    return out


if __name__ == "__main__":
    if len(sys.argv) == 2:
        confirm(Path(sys.argv[1]))
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
