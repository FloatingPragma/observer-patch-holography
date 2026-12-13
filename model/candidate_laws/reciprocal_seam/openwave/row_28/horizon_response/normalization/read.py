"""When does one class of equal sign readings fix the radial location?"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import acos, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ...record_ball.recovery.ports import read as ports

from ...record_ball.recovery.screen import read as sky

HERE = Path(__file__).resolve().parent
AXES = "XYZ"
REFERENCE = "home"
HOLD = "-Z"


def frequencies():
    """Pairs [plus,minus] are joint weights with the named probe disclosure."""
    out = {}
    for name, axis in zip(AXES, np.eye(3), strict=True):
        samples = sky.trial(axis)
        for sign, key in (("+", "retained"), ("-", "other")):
            branch = samples[key]
            assert branch["u"] == 0.5 and branch["maximum"] == 0
            out[sign + name] = branch["axes"]
        both = np.add(out["+" + name], out["-" + name])
        np.testing.assert_array_equal(both, np.full((3, 2), 0.5))
        out[REFERENCE] = both.tolist()
    return out


def compare(rows, first, second):
    """Square the overlap of measured binary probabilities, retaining the minimum."""
    values = []
    for a, b in zip(rows[first], rows[second], strict=True):
        p, q = (Q(x[0]) / sum(map(Q, x)) for x in (a, b))
        # The two products coincide for two fair coins. Otherwise one vanishes.
        u, v = p * q, (1 - p) * (1 - q)
        assert u == v or u * v == 0
        values.append(4 * u if u == v else u + v)
    return min(values)


def geometric_control(q):
    """Dimensionless cosines for the same axes on an interior round shell."""
    points = np.vstack(
        ([0.0, 0.0, 0.0, 1.0], np.c_[np.eye(3) * sqrt(1 - q * q), np.full(3, q)])
    )
    gram = points @ points.T
    return dict(
        radial_cos=sky.reports.rnd(gram[0, 1]),
        transverse_cos=sky.reports.rnd(gram[1, 2]),
        radial_over_radius=sky.reports.rnd(acos(gram[0, 1])),
        transverse_over_radius=sky.reports.rnd(acos(gram[1, 2])),
    )


def one_extra_sign(src):
    """Recover all port directions by the independent split readout."""
    data = ports.HERE / "record.json"
    saved = json.loads(data.read_bytes())
    assert all(
        saved[k] == v
        for k, v in src.items()
        if k in ("release", "manifests", "sites", "ports")
    )
    rows = [ports.trial(i) for i in ports.PORTS]
    assert saved["colour"] == [b for _, b in rows]
    assert saved["faces"] == [list(t) for t in ports.FACES]
    # Exact registered colour frame and the splitter's reversal of the Y sign.
    frame, _ = ports.cell.oriented_cell_frames()
    vectors = frame.T * sp.diag(1, -1, 1)
    length2 = sp.expand(vectors[0, :].dot(vectors[0, :]))
    actual = np.array([v for v, _ in rows])
    expected = np.asarray(vectors / sp.sqrt(length2), float)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
    opposite, plus, minus = [], [], []
    for i, j in combinations(ports.PORTS, 2):
        value = sp.simplify(vectors[i, :].dot(vectors[j, :]) / length2)
        c = sp.sqrt(5) / 5
        assert value in (-1, -c, c)
        group = opposite if value == -1 else plus if value == c else minus
        group.append([i, j])
        assert abs(actual[i] @ actual[j] - float(value)) < 1e-12
    assert set(map(tuple, plus)) == ports.EDGES
    assert (len(opposite), len(plus), len(minus)) == (6, 30, 30)
    for i, j in opposite:
        for k in set(ports.PORTS) - {i, j}:
            assert sum(sorted((k, u)) in plus for u in (i, j)) == 1
    tied = [i for i in ports.PORTS if vectors[i, 0] == 0]
    hits = [[i, j] for i, j in opposite if i in tied and j in tied]
    assert len(hits) == 2
    return dict(
        ports_sha256=sha256(data.read_bytes()).hexdigest(),
        opposite_pairs=opposite,
        two_nonzero_classes=[len(plus), len(minus)],
        x_orthogonal_pairs=hits,
        sign_x_plus_given_01=ports.ball.vector((1 + actual[:, 0]) / 2),
    )


def read():
    src = sky.reports.channel.panel(None)
    parent = sky.HERE / "record.json"
    meta = json.loads(parent.read_bytes())
    keys = ["release", "manifests", "ports", "sites"]
    assert all(src[k] == meta[k] for k in keys)
    assert src["sites"][1] == 1597151118
    rows = frequencies()
    fit, held = {}, {}
    for a, b in combinations([REFERENCE, *[k for k in rows if k != REFERENCE]], 2):
        value = compare(rows, a, b)
        (held if HOLD in (a, b) else fit)[a + " " + b] = str(value)
    assert list(fit.values()).count("1/2") == 13
    assert list(held.values()).count("1/2") == 5
    assert held["+Z -Z"] == "0"
    return dict(
        **{k: src[k] for k in keys},
        sky_sha256=sha256(parent.read_bytes()).hexdigest(),
        sign_order=list(AXES),
        joint_sign_probabilities=rows,
        squared_minimum_overlap=fit,
        reserved=held,
        extra_axis=one_extra_sign(src),
        horizon_control=geometric_control(0.0),
        square_root_control=geometric_control(1 / sqrt(2)),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
