"""Independent exact checks of the aperture and the exterior reconstruction."""

import json
import sympy as sp
from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.escape import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())


def test_replay_and_rank():
    assert m.run(DATA["geometry"]) == DATA
    links, d, c, area, taps = m.topology(DATA["geometry"])
    h = sp.Matrix(DATA["response"])
    assert h.det() == sp.Rational(1, 3**15)
    assert h[3:, :3] == sp.Matrix([[75, 5, 10], [0, 71, 5], [0, 5, 75]]) / 405
    assert all(h[[k for k in range(6) if k != i], :].rank() == 5 for i in range(6))
    assert sp.Matrix(DATA["work_from_records"]).is_positive_definite
    # All six sides of the three receivers lie on elementary faces.
    assert (taps * c).applyfunc(abs) * area.diagonal().T == sp.ones(3, 1) * 2
    # A gradient of compact potential changes local charge. The outside
    # taps cannot see it, even though the central cut can.
    inside = [i for i in range(c.rows) if any(c[i, :3])]
    centre = sorted(set(sum(links, ()))).index(664)
    grad = -d[centre, :].T
    assert (d * grad)[centre] == -3 and grad.dot(grad) == 3
    assert not any(c.T * grad) and not any(taps * grad)
    assert sum(abs(grad[i]) for i in inside) == 3


def test_registered_loop():
    links, d, c, area, taps = m.topology(DATA["geometry"])
    start = {int(x): v for x, v in DATA["labels"].items()}
    forward = DATA["booked_loop"]
    for sign, moves in [(-1, forward), (1, forward[::-1])]:
        stocks = start.copy()
        e = sp.zeros(len(links), 1)
        for x, y in moves:
            k = links.index(m.edge(x, y))
            op = swap_term(stocks[x], stocks[y])
            e[k] += op.flux * (1 if x < y else -1)
            stocks[x], stocks[y] = op.left, op.right
        assert stocks == start and e == sign * c[:, 0] and (d * e).is_zero_matrix
        assert e.dot(e) / 36 == sp.Rational(1, 6)


def test_random_sign_controls():
    h = sp.Matrix(DATA["response"])
    assert sp.Matrix(DATA["magnetic_control"]) == sp.Matrix([0, 0, 0, 1, -1, 0]) / 27
    assert sp.Matrix(DATA["random_loop"]["variance"]) == h[:, 0].applyfunc(
        lambda v: v**2
    )
    # Y and -Y have the same full symmetrized second moments.
    # The mixed moment with the incident magnetic reading on face 8 differs.
    x = DATA["cross_control"]
    y, z = map(sp.Matrix, x["positive_branch"])
    assert y * y.T == z * z.T and y[4] == -z[4] == -sp.Rational(1, 54)
    assert x["outside"][8] == "1" and x["cost"] == "1/18"


def test_all_exterior_columns():
    # All 70 link and 12 face coordinates, also admitting arbitrary electric
    # inputs from omitted faces at count two on their boundary links.
    links, d, c, A, t = m.topology(DATA["geometry"])
    want, inside, owners, inner, magnetic = m.recovery(links, d, c, A, t)
    open_edges = [i for i in range(c.rows) if sum(abs(k) for k in c[i, :]) == 1]
    assert (t[:, open_edges]).is_zero_matrix
    eye = sp.eye(c.rows + c.cols + len(open_edges))
    e1, b1 = eye[: c.rows, :], eye[c.rows : c.rows + c.cols, :]
    e0 = e1 - c * b1 / 3
    b2 = b1 - A.inv() * c.T * e1 / 3
    e2 = e1 + c * b2 / 3
    for k, i in enumerate(open_edges):
        e2[i, :] += eye[c.rows + c.cols + k, :]
    e3 = e2 + c * (b2 - A.inv() * c.T * e2 / 3) / 3
    q = d[owners, :] * e1
    assert d[owners, :] * e2 == q
    first = inner(t * e0, e1[want, :], t * e1, t * e2, q)
    second = inner(t * e1, e2[want, :], t * e2, t * e3, q)
    mag = magnetic(first, second, b2[5, :])
    assert (first, second, mag) == (e1[inside, :], e2[inside, :], b2[:3, :])
    # Hence every symmetric quadratic expectation of these readings is
    # determined by the indicated exterior means and two-reading products.
