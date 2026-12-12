"""Compare native free steps with the exterior recurrence and altered cut."""

from fractions import Fraction as Q
from itertools import combinations
import json
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.port import (
    read as r,
)


def test_records():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


@pytest.mark.parametrize("extension", [False, True])
def test_delays(extension):
    # Diagnostic continuations only. Evolve the full retained finite field.
    # In one extension join all dangling incidences to an additional face.
    _, p, C, A, u, v = r.chart(False)
    if extension:
        from sympy import diag

        second = r.pump.Matrix([-int(i < 0) for i in p["right"]])
        C = C.row_join(second)
        A = diag(A, Q(len([i for i in second if i]), 6))
    g, c = C[u, 2], C[v, 2]
    update = A.inv() * C.T / 3
    Ko = C[v, :] * A.inv() * C[v, :].T
    horizon = 13

    def evolve(arm):
        y = C[:, arm]
        b = A[:, 0] * 0
        prev = c * 0
        history = []
        for t in range(horizon):
            history.append(r.slots(p, list(y)))
            out, driving = y[v, :], g.dot(y[u, :])
            b -= update * y
            # An intentionally nonlinear interior control depending on
            # the full response. No exterior drive.
            sign = 1 if y[7] > 0 else -1
            drive = (sign * arm if t % 3 else sign) * C[:, (0, 1, 3)[t % 3]]
            y = y + C * b / 3 + drive
            assert y[v, :] == 2 * out - prev - Ko * out / 9 - c * driving / 171
            prev = out
        return history

    a, b = evolve(0), evolve(3)

    # Delay only one observer, identically across both histories.
    def pause(rows):
        return [(*v[:3], *rows[max(k - 1, 0)][3:]) for k, v in enumerate(rows)]

    for x, y in ((a, b), (pause(a), pause(b))):
        for i, j in combinations(range(6), 2):
            for n in range(horizon):
                assert r.difference(x, y, i, j, n) == 0


def test_two_faces():
    # Independent coupling to a second face. This is an altered matrix,
    # not a purported completion of the enrolled contacts.
    _, p, C, A, _, _ = r.chart(False)
    g = C[:, 2]
    K = C * A.inv() * C.T

    def first(v, extra):
        return r.slots(p, v - (K * v + extra * extra.dot(v)) / 9)

    assert g.dot(C[:, 0]) == -5
    for f in (8, 15):
        extra = C[:, f] + C[:, 0]
        a, b = [first(C[:, k], extra) for k in (0, 3)]
        # A second exit can be invisible at the first comparison.
        assert (a[0] * b[3] - b[0] * a[3] != 0) == (f == 15)
