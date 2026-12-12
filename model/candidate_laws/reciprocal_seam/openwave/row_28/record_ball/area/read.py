"""A single local sign after the two orientations of a middle contact.

Commissioned on the four addresses of the Level 202 record ball. The
simulation propagates the four stocks. It reads only the chosen sign at a.
"""

import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import read as ball

HERE = Path(__file__).resolve().parent
IDENTITY = ball.IDENTITY
X = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
Y = np.diag([1, 1j]) @ X
AXES = (X, Y, IDENTITY)  # Frames taking the first colour to positive X, Y, Z.
SOURCE = np.eye(16)[:, 9]  # k,a,b,j have labels 2,1,1,2.


def prepare(left, right, first=X, second=Y):
    # Two independent pairs. The rotations could be applied before each
    # outer contact since the same rotation acts on both its stocks.
    ka = np.kron(first, first) @ ball.exchange(left)
    bj = np.kron(second, second) @ ball.exchange(right)
    return np.kron(ka, bj) @ SOURCE


def detector(psi, axis, angle):
    state = np.kron(np.kron(IDENTITY, ball.exchange(angle)), IDENTITY) @ psi
    read = np.kron(np.kron(IDENTITY, AXES[axis].conj().T), np.eye(4)) @ state
    weights = (abs(read.reshape(2, 2, 4)) ** 2).sum(axis=(0, 2))
    assert abs(sum(weights) - 1) < 1e-12
    return float(weights[0] - weights[1])


def turns(psi, axis=2, h=pi / 2):
    return [detector(psi, axis, v) for v in (h, -h)]


def components(angle, frame, left):
    # Read component i by cycling which reference and output axis we use.
    # At the left input, e_i cross e_(i+1) points along e_(i+2).
    # At the right input, e_(i+2) cross e_i points along e_(i+1).
    values = []
    for i in range(3):
        if left:
            v = prepare(angle, 0, frame, AXES[(i + 1) % 3])
            p, m = turns(v, (i + 2) % 3)
        else:
            v = prepare(0, angle, AXES[(i + 2) % 3], frame)
            p, m = turns(v, (i + 1) % 3)
        values.append(p - m)
    return np.array(values)


def compare(left, right, first=X, second=Y):
    forward, reverse = turns(prepare(left, right, first, second))
    x = components(left, first, True)
    y = components(right, second, False)
    return dict(
        exposure=ball.vector([left, right]),
        Z=ball.vector([forward, reverse]),
        signed_area=ball.rounded(forward - reverse),
        reference_XYZ=[ball.vector(x), ball.vector(y)],
        trace=ball.rounded(x @ x + y @ y),
    )


def paired_control():
    # Same inventory, in order 1,1,2,2. This time correlate a,b with each other,
    # leaving the outer partners untouched.
    state = np.kron(np.kron(IDENTITY, ball.exchange(pi / 2)), IDENTITY) @ np.eye(16)[:, 3]
    return state


def local_signs(psi):
    readings = []
    for axis in (1, 2):
        grouped = np.moveaxis(psi.reshape(2, 2, 2, 2), axis, 0).reshape(2, 8)
        readings.append(ball.vector(ball.signs(ball.marginal(grouped))))
    return readings


def record(root=None):
    source = ball.path(root)
    parent = HERE.parent / "record.json"
    raw = parent.read_bytes()
    original = json.loads(raw)
    assert all(original[k] == v for k, v in source.items())
    # Only colours 1 and 2 are changed relative to the parent preparation.
    assert ball.CHARGE_THIRDS[1] == ball.CHARGE_THIRDS[2] == 1
    settings = [compare(s, s) for s in (0, pi / 6, pi / 4, pi / 3, pi / 2)]
    for row, single in zip(settings, original["settings"], strict=True):
        assert row["exposure"] == [single["angle"]] * 2
        assert [row["signed_area"]] * 2 == single["angular_info"]
    correlated = paired_control()
    return dict(
        **source,
        one_site_record_sha256=sha256(raw).hexdigest(),
        archived_trials=False,
        active_labels=[2, 1, 1, 2],
        reserve_labels=[1, 1, 5, 5],
        middle_exposures=ball.vector([pi / 2, 3 * pi / 2]),
        settings=settings,
        controls={
            "unequal_XY": compare(0, pi / 3),
            "parallel_XX": compare(0, 0, X, X),
            "reversed_YX": compare(0, 0, Y, X),
            "independent_centre_XYZ": local_signs(prepare(pi / 2, pi / 2)),
            "correlated": dict(
                active_labels=[1, 1, 2, 2],
                precontact_XYZ=local_signs(correlated),
                Z=ball.vector(turns(correlated)),
            ),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
