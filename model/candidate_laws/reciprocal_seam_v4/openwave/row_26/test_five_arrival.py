"""Hold back two angular readings, then reverse the occupied guide."""

import json
import numpy as np

from . import five_arrival as f
from .test_five_reference import close, middle

DATA = json.loads(f.OUT.read_bytes())
SIGN = np.array([1, -1])
G = np.einsum("aij,bji->ab", f.RAYS, f.RAYS - f.RAYS.conj()).real


def arrival(start, offset):
    reached = {start}
    for count in range(1, 14):
        left = f.m.VISITS[(count - 1 + offset) % 4]
        pair = {left, left + 1}
        if reached & pair:
            reached |= pair
        if 4 - start in reached:
            return count
    raise AssertionError


def predict(a, b, w):
    # The other two entries of row three have no role in either branch.
    chol = np.linalg.cholesky(b)
    first = np.linalg.solve(chol, w[:2].T).T
    size = np.linalg.norm(first[0])
    mix = np.linalg.solve(a[:2, :2], a[:2, 2])
    normal = np.cross(*first)
    normal /= np.linalg.norm(normal)
    radius = size * np.sqrt(1 - mix @ a[:2, 2])
    centre = mix @ w[:2]
    offset = radius * (chol @ normal)
    pivot = abs(offset).argmax()
    assert abs(offset[pivot]) > 0.01
    predicted = centre + np.sign((w[2, pivot] - centre[pivot]) * offset[pivot]) * offset
    return size, predicted


def test_records_and_timings():
    assert [(arrival(4, j), arrival(0, j)) for j in range(4)] == [
        (6, 11),
        (5, 10),
        (4, 13),
        (7, 12),
    ]
    assert DATA["holders"] == list(f.m.SITES)
    assert DATA["visits"] == list(f.m.VISITS)
    assert DATA["settings"] == {str(i): a for i, a in f.SLOTS.items()}
    assert DATA["first"] == {str(i): arrival(i, 0) for i in f.SLOTS}
    assert DATA["scale"] == f.m.e.UNIT
    arms = dict(f.inputs())
    assert arms.keys() == DATA["records"].keys()
    for name, x in arms.items():
        for site in (0, 4):
            y = np.array(DATA["records"][name][str(site)]) / DATA["scale"]
            close(f.signal(x, site), y, 1.5e-11)
            assert y.min() >= 0 and y.max() <= 1
            close(y[0, :, :, 0, :], y[0, :, :, 1, :], 1.5e-11)
            local = (
                x.reshape(3, 81, 3, 81).trace(axis1=1, axis2=3)
                if site == 0
                else x.reshape(81, 3, 81, 3).trace(axis1=0, axis2=2)
            )
            close(local, np.eye(3) / 3)
    for site in (0, 4):
        close(middle(arms["reference"]), middle(arms[f"reset_{site}"]))
    for name, y in f.m.inputs(f.m.middle()):
        close(middle(arms[name]), y)


def test_held_angles_and_receiver_controls():
    gains = {}
    for name, row in DATA["records"].items():
        transfer = {}
        for site in (0, 4):
            i, j = f.SLOTS[site], f.SLOTS[4 - site]
            a, b = G[np.ix_(i, i)], G[np.ix_(j, j)]
            v = np.array(row[str(site)])[-1] / DATA["scale"] @ SIGN @ SIGN
            gain, third = predict(a, b, v)
            assert gain > 0.046
            close(v[2], third, 2e-10)
            close(v @ np.linalg.solve(b, v.T), gain**2 * a, 2e-11)
            transfer[site] = v / gain
            close(transfer[site], G[np.ix_(i, j)], 8e-10)
            gains[site, name] = gain
            # One incorrectly reversed polarimeter reading fails the frame check.
            bad = v.copy()
            bad[1, 0] *= -1
            assert np.linalg.norm(bad @ np.linalg.solve(b, bad.T) - gain**2 * a) > 0.001
        close(transfer[4], transfer[0].T, 1e-9)
    for site in (0, 4):
        close(gains[site, "uniform"], 1 / 8, 2e-10)
        close(gains[site, "reference"], gains[site, f"reset_{site}"], 2e-10)
        assert abs(gains[site, "reference"] - gains[site, f"reset_{4 - site}"]) > 0.0078
        assert gains[site, "sum"] - gains[site, "difference"] > 0.0129
