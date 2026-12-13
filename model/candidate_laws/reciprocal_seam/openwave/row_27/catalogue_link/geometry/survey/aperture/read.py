"""Two independent source-free input circuits at a pair of outside contacts."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from mpmath import iv
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.capacity import (
    channel,
)
from .. import read as survey

HERE = Path(__file__).resolve().parent
SITES = (10, 23)
F = survey.real


def area(p, gradient):
    edges = [tuple(t[:4:3]) for t in p["taps"]]
    assert all(gradient[j] == 0 for j in (6, 7, *SITES))
    pulse, V = channel.material.patch()
    contacts = [edges[j] for j in SITES]
    assert all(pulse[t] == -Q(1, 3) for t in contacts)
    assert channel.material.MATCHED == survey.MATCHED
    stations = []
    for cols in survey.MATCHED:
        val = V(cols)
        a, b = [val[t] for t in contacts]
        assert b == 4 - 6 * a
        stations.append([a, b])
    shifts = [(a + w, b + w) for a, b in stations for w in (0, -Q(1, 3))]
    results = {}
    for key, x in (
        ("cross", (-1, 0, 1)),
        ("field_null", (1, -2, 1)),
        ("reverse", (1, 0, -1)),
    ):
        weights = [Q(n * sign, 2) for n in x for sign in (-1, 1)]
        assert all(
            sum(v[i] * u for v, u in zip(shifts, weights, strict=True)) == 0
            for i in range(2)
        )
        d = [
            sum(v[i] * v[j] * u for v, u in zip(shifts, weights, strict=True))
            for i, j in ((0, 0), (0, 1), (1, 1))
        ]
        w = sum(
            Q(5, 12) * (Q(1, 2) - z[0]) * n for z, n in zip(stations, x, strict=True)
        )
        assert d == [Q(4, 5) * w, -2 * w, -Q(24, 5) * w]
        results[key] = dict(work=str(w), covariance=list(map(str, d)))
    # K = C A^-1 C^T. The shared face has opposite orientations.
    C = survey.bridge.paths.r.incidence(p)
    T = C[list(SITES)]
    K = (T * np.array([Q(6, k) for k in p["corners"]])) @ T.T
    assert K.tolist() == [[Q(20, 19), -Q(1, 19)], [-Q(1, 19), Q(20, 19)]]
    # The second tap has a degree-two endpoint at 1240.
    relay = contacts[1][1]
    assert relay == survey.PREFIX + 1240
    local = [(i, x) for i, x in enumerate(edges) if relay in x]
    assert {i for i, _ in local} == {21, 23}
    # Tighter norm by potentials +1/5, -2/5. Include the third 1243 link
    # even though its bridge has no face column.
    assert Q(2, 5) ** 2 + 2 * Q(1, 5) ** 2 + Q(2, 5) ** 2 == Q(2, 5)
    assert 108 * Q(2, 5) * K[1, 1] < 7**2
    assert 12 * K[0, 0] ** 2 > 3**2
    assert 12 * (K[0, 0] + K[1, 1] - 2 * K[0, 1]) ** 2 > 7**2
    assert max(abs(t[1]) for t in shifts) < Q(6, 5)
    return dict(
        contacts=[p["taps"][j][:6] for j in SITES],
        stationary=[[str(x) for x in row] for row in stations],
        slopes=results,
    )


def return_slope(d):
    v = iv.exp(-iv.mpf([3, 11]) / 5832)
    q = F(Q(5, 11016))
    h = F(survey.HALF)
    return -v * iv.sin(F(d)) * iv.sin(h) * iv.sin(q)


def run(full=False):
    p, writer, gradient, j = channel.launch()
    assert j == 10
    result = survey.run(full)
    assert result == json.loads((survey.HERE / "readings.json").read_bytes())
    assert channel.b.r.PIN == result["manifest_sha256"]
    C = survey.bridge.paths.r.incidence(p)
    pilot = C[:, 0].tolist()
    assert all(a * b == 0 for a, b in zip(writer, pilot, strict=True))
    assert all(
        sum(x * x for x in arm) == 6 and arm[6] == arm[7] == arm[10] == arm[23] == 0
        for arm in (writer, pilot)
    )
    assert all(
        sum(x * y for x, y in zip(arm, gradient, strict=True)) == 0
        for arm in (writer, pilot)
    )
    unit = [int(i == 7) for i in range(len(C))]
    arms = [pilot, writer, unit]
    if full:
        survey.bridge.paths.r.collider([dict(**p, arms=arms)])
    # Each queried tap has both adjacent faces in this chart.
    assert all(min(p["left"][i], p["right"][i]) >= 0 for i in [7, *SITES])
    step = channel.material.price.send.step
    x, y, u = [step(p, a) for a in arms]
    assert x[7] == x[10] and y[7] == y[10]
    assert [[171 * v[j] for j in SITES] for v in [x, y, u]] == [
        [-5, -14],
        [1, -1],
        [-20, 1],
    ]
    det = x[10] * y[23] - x[23] * y[10]
    assert det == Q(1, 1539)
    assert [x[j] - 15 * y[j] for j in SITES] == [u[j] for j in SITES]
    checks = []
    for m, n in ((1, 0), (0, 1), (1, 5), (1, -5)):
        a, b = [m * x[j] + n * y[j] for j in SITES]
        assert (-9 * (a + b), 9 * (14 * a - 5 * b)) == (m, n)
        checks.append(
            dict(
                trips=[m, n],
                work=str(Q(m * m + n * n, 6)),
                first=[str(a), str(b)],
                clock=str(a / 54),
            )
        )
    j, k = return_slope(x[7] / 54), return_slope(y[7] / 54)
    assert j > 0 and k < 0
    holders = [p["taps"][t][o] for t in (10, 23) for o in (0, 3)]
    hands = survey.bridge.marker.flight.hands(holders, 77341)
    return dict(
        release=result["release"],
        run=result["run"],
        manifest_sha256=result["manifest_sha256"],
        survey_sha256=sha256((survey.HERE / "readings.json").read_bytes()).hexdigest(),
        first_determinant=str(det),
        trials=checks,
        unit_return=[str(u[i]) for i in SITES],
        pilot=survey.bounds(j),
        writer=survey.bounds(k),
        determinant_ratio_lag_two=survey.bounds(j - 15 * k),
        hands=hands,
        measurement=area(p, gradient),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run(args.full)
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified the two-input survey, first returning determinant and covariance."
        )
    else:
        print(json.dumps(data, allow_nan=False, indent=2))
