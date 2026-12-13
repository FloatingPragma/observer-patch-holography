"""Independent signed-column and clock checks on the two counts."""

from fractions import Fraction as Q
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.echo import (
    read,
)


def test_replay():
    assert read.run() == json.loads((read.HERE / "readings.json").read_bytes())


def test_complete_cones_and_columns():
    p, _, _ = read.direction.prepare()
    # Rebuild the contact matrix without either flight stepper.
    E = len(p["taps"])
    C = np.zeros((E, len(p["ids"])), dtype=object)
    for j, (a, b) in enumerate(zip(p["left"], p["right"], strict=True)):
        assert a >= 0
        C[j, a] += 1
        if b >= 0:
            C[j, b] -= 1
    f, g = [p["ids"].index(k) for k in (77461, 77347)]
    assert all(
        a not in (0, 1, 2, 3)
        for a, b in zip(p["left"], p["right"], strict=True)
        if b < 0
    )
    assert sum(abs(C[:, f])) == sum(abs(C[:, g])) == 6
    H = (C * np.array([Q(2, 3 * k) for k in p["corners"]], dtype=object)) @ C.T
    row = read.marker.HERE / "readings.json"
    stars = json.loads(row.read_bytes())["cases"]
    # A restricted exterior completion cannot change readings here:
    # only the first source ring and the two pilot faces require full rims.
    contacts = {tuple(t[:6]): j for j, t in enumerate(p["taps"])}
    unit = np.eye(E, dtype=object)[:, 6]
    pilot = np.column_stack((3 * C[:, f], 3 * C[:, g]))
    first = unit - H @ unit
    assert first[23] == -Q(1, 9) and first[37] == 0
    assert H[37, 7] == -Q(1, 171)
    second = unit - 3 * (H @ unit) + H @ (H @ unit)
    joint = np.column_stack([second, pilot - H @ pilot])
    considered = {23, 37} | {
        contacts[tuple(t)]
        for star in stars
        for site in [star, *star["taps"]]
        for t in site["contacts"]
    }
    assert all(p["right"][j] >= 0 for j in considered)
    # One exterior face borders P. Even granting every unknown side the
    # same face, or a different face, the queried coefficients cannot change.
    missing = np.flatnonzero(np.array(p["right"]) < 0)
    unlisted = np.eye(E, dtype=object)[:, missing]
    for block in (unlisted, unlisted.sum(axis=1, keepdims=True)):
        K = H + Q(1, 9) * block @ block.T
        deeper = np.column_stack(
            [unit - 3 * (K @ unit) + K @ (K @ unit), pilot - K @ pilot]
        )
        assert deeper[list(considered)].tolist() == joint[list(considered)].tolist()
    a0 = stars[0]["taps"][0]["contacts"][0]
    assert a0[0] == 1360241596 and a0[1] == 0
    taps = joint[[23, 37, contacts[tuple(a0)]]]
    assert taps.tolist() == [
        [-Q(127, 513), Q(1, 19), Q(4, 57)],
        [-Q(1, 1539), Q(1, 19), Q(4, 57)],
        [0, -Q(1, 6), 0],
    ]
    for star in stars:
        for i, t in enumerate(star["contacts"]):
            sign = 1 if t[0] == star["owners"][0] else -1
            j = contacts[tuple(t)]
            assert first[j] == 0 and not any(pilot[j])
            assert (sign * joint[j]).tolist() == ([1, -1, 0][i] * taps[1]).tolist()
    for vector in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (Q(3, 2), 7, -2)):
        w, m, n = vector
        assert read.decode(*(taps @ vector)) == (w, Q(3 * m + 4 * n, 57), m, n)
    assert (taps @ [0, 4, -3]).tolist() == [0, 0, -Q(2, 3)]
    # Start the source a count late. Held 23 at one is then zero.
    late = 3 * first
    assert 9 * (late[23] - late[37]) / 20 == -Q(3, 20)
    # Halving the common step preserves routing, orientation, and motion.
    # The old decoder must no longer close for the same source.
    quarter = H / 4
    changed = unit - 3 * (quarter @ unit) + quarter @ (quarter @ unit)
    assert 9 * (changed[23] - changed[37]) / 20 != -quarter[23, 6] != 0
    assert read.decode(changed[23], changed[37], 0)[0] != 1


def test_resolution():
    # If the three count-two differences are resolved to 1/38, integer
    # trip recovery by rounding succeeds at every corner.
    from itertools import product

    for signs in product((-1, 1), repeat=3):
        w, x, m, n = read.decode(*(Q(i, 38) for i in signs))
        assert abs(w) <= Q(81, 10 * 38) and abs(x) <= Q(191, 190 * 38)
        assert max(abs(m), abs(n)) < Q(1, 2)
