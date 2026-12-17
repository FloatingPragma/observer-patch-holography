"""Spatial and temporal frame changes using a single origin's short return counts."""

import json
from fractions import Fraction as F
from itertools import pairwise, permutations
from math import sqrt

import numpy as np

from . import contact_walk as walk
from . import return_reader as reader
from .registration import HERE, digest

END = reader.END
LOOP = "AFEGA"


def timing(counts, o):
    """Recover radius and the two directed times in the midpoint convention of o."""
    p = END.index(o)
    t = np.zeros((4, 4))
    f = {k: reader.leading(v) for k, v in counts.items() if len(k) <= 4}
    assert len(f) == 9
    for i, j in permutations(range(4), 2):
        a, b = END[i], END[j]
        if i == p or j == p:
            k = b if i == p else a
            t[i, j] = f[o + k + o] / 2
        else:
            t[i, j] = f[o + a + b + o] - (f[o + a + o] + f[o + b + o]) / 2
    return t


def chart(t, o):
    """Only the six nonzero symmetric distances enter the Euclidean reconstruction."""
    r = (t + t.T) / 2
    p = END.index(o)
    g = (r[p, None, :] ** 2 + r[p, :, None] ** 2 - r**2) / 2
    others = [(p + j) % 4 for j in (1, 2, 3)]
    x = np.zeros((4, 3))
    x[others] = np.linalg.cholesky(g[np.ix_(others, others)])
    assert np.max(abs(np.linalg.norm(x[None] - x[:, None], axis=2) - r)) < 1e-12
    return x


def track(t, x, word):
    indices = [END.index(i) for i in word]
    origin = x[indices[0]]
    dt = np.array([t[i, j] for i, j in pairwise(indices)])
    assert np.min(dt) > 0
    dx = np.diff(x[indices], axis=0)
    return np.r_[0.0, dt.cumsum()], x[indices] - origin, dx / dt[:, None]


def alignment(data, p, q):
    t, x = data[p]
    u, y = data[q]
    i, j = END.index(p), END.index(q)
    # Spatial correspondence uses the four common reports. Temporal shear
    # is predicted from p's short circuits, independently of q's durations.
    idx = [k for k in range(4) if k != i]
    rot = np.linalg.solve(x[idx] - x[i], y[idx] - y[i])
    shift = y[i] - x[i] @ rot
    skew = (t - t.T) / 2
    change = -skew[j]
    errors = [
        np.max(abs(x @ rot + shift - y)),
        np.max(abs(rot.T @ rot - np.eye(3))),
        np.max(abs(t + change[None, :] - change[:, None] - u)),
    ]
    w = 0
    naive = 0.0
    for path in reader.cycles():
        s, origin, v = track(t, x, path)
        expected, actual, b = track(u, y, path)
        inc = np.array([change[END.index(a)] for a in path])
        corrected = s + inc - inc[0]
        pred = (v @ rot) * (np.diff(s) / np.diff(corrected))[:, None]
        errors.extend(
            [
                np.max(abs(corrected - expected)),
                np.max(abs(origin @ rot - actual)),
                np.max(abs(pred - b)),
            ]
        )
        naive = max(naive, float(np.max(np.linalg.norm(v @ rot - b, axis=1))))
        w += 1
    bearings = (x[None] - x[:, None]) / np.where(t == 0, 1, (t + t.T) / 2)[:, :, None]
    target = (y[None] - y[:, None]) / np.where(u == 0, 1, (u + u.T) / 2)[:, :, None]
    errors.append(np.max(abs(bearings @ rot - target)))
    return {
        "matrix": rot.tolist(),
        "offset": shift.tolist(),
        "clock_shift_up_to_constant": change.tolist(),
        "words": w,
        "maximum_error": float(max(errors)),
        "ignoring_clock_shift": naive,
    }


def layer_control():
    # An independent comparison using the rank-three slow band on exactly
    # the same named endpoints. The comparison never enters the clock inversion.
    tape = json.loads((HERE / "encounters.json").read_bytes())
    rates = json.loads((HERE / "walk_polarization.json").read_bytes())["terminal"]
    result = []
    for bank, pilot in zip(walk.BANKS, walk.PILOTS, strict=True):
        captured = walk.responses(tape["local_program"], bank, rates, pilot)
        x = walk.initial(captured, "A")[[walk.NAMES.index(a) for a in END]]
        result.append(np.linalg.norm(x[None] - x[:, None], axis=2))
    assert np.max(abs(result[0] - result[1])) < 1e-12
    return {
        "polarization_sha256": digest(HERE / "walk_polarization.json"),
        "encounters_sha256": digest(HERE / "encounters.json"),
        "distances": result[0].tolist(),
        "volume_times_six": float(abs(np.linalg.det(x[1:] - x[0]))),
    }


def gram_minors(matrix):
    """Leading determinants by exact symmetric elimination on dyadic distances."""
    a = [[F(float(x)) for x in row] for row in matrix]
    out = []
    det = F(1)
    while a:
        det *= a[0][0]
        out.append(det)
        a = [
            [x - row[0] * y / a[0][0] for x, y in zip(row[1:], a[0][1:], strict=True)]
            for row in a[1:]
        ]
    return out


def run():
    raw = reader.read()
    by_clock = raw["by_clock"]
    rec = {}
    data = {}
    for o in END:
        t = timing(by_clock[o]["counts"], o)
        x = chart(t, o)
        data[o] = (t, x)
        ts, pos, v = track(t, x, LOOP)
        for word in reader.cycles():
            local = word[0]
            expected = reader.Series.read(by_clock[local]["probability"][word])
            assert track(t, x, word)[0][-1] == expected.first
        rec[o] = {
            "front_durations": t.tolist(),
            "points": x.tolist(),
            "loop_times": ts.tolist(),
            "loop_displacements_from_start": pos.tolist(),
            "loop_velocities": v.tolist(),
            "speeds": np.linalg.norm(v, axis=1).tolist(),
        }
    t = data["A"][0]
    dist = (t + t.T) / 2
    assert dist[0, 1] == dist[2, 3] == 1.5
    assert (dist[:2, 2:] == 2.5).all()
    expanded = raw["seven_clocks"]
    seven = END + "CBD"
    d = np.array(
        [[expanded[a + b][0] / 2 if a != b else 0 for b in seven] for a in seven]
    )
    assert np.array_equal(d, d.T) and np.array_equal(d[:4, :4], dist)
    g = (d[0:1, :] ** 2 + d[:, 0:1] ** 2 - d**2)[1:, 1:] / 2
    dets = gram_minors(g)
    assert min(dets) > 0
    r = F(3, 2)
    l = F(5, 2)
    height2 = l * l - r * r / 2
    radius2 = l * l / 4 + r * r / 8
    first = reader.Series.read(by_clock["A"]["probability"][LOOP])
    # A late circuit need not determine the intervening intervals.
    late = []
    for i, j in pairwise(LOOP):
        flight = reader.Series.read(raw["first"][i][j])
        late.append(first.values[0] * flight.values[1] / flight.values[0])
    assert sum(late) == first.values[1]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "return_words_sha256": digest(reader.blind.SOURCE),
        "order": END,
        "distances": dist.tolist(),
        "example": LOOP,
        "front_count": by_clock["A"]["counts"][LOOP][first.first],
        "front_probability": str(first.values[0]),
        "one_visit_late_by_leg": list(map(str, late)),
        "frames": rec,
        "alignment": {p + q: alignment(data, p, q) for p, q in permutations(END, 2)},
        "height_squared": str(height2),
        "volume_times_six_squared": str(r**4 * height2),
        "circumradius_squared": str(radius2),
        "circumradius": sqrt(float(radius2)),
        "seven_order": seven,
        "seven_radar": d.tolist(),
        "leading_gram_minors": list(map(str, dets)),
        "port_control": layer_control(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
