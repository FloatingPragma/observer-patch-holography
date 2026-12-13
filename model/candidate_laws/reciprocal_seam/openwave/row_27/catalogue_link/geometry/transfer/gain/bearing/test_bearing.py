"""Independent checks of conditional launches, current balance and angular precision."""

from itertools import product
import json
from math import asin, degrees, sqrt

import sympy as s

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.gain.bearing import (
    read as r,
)


def receipt():
    return json.loads((r.HERE / "readings.json").read_text())


def test_receipt_and_same_launch():
    assert r.run() == receipt()
    edges, D, F, A = r.release.chart()
    for high in (False, True):
        st, _ = r.release.setup(edges, D, high, False, still=True)
        for y, arm in [(1042, "low"), (1055, "high")]:
            # Same calibrated exit on either source. Neither order chosen by the ballot.
            _, _, impulse = r.gain.parent.execute(st, edges, [(1054, y)])
            q = r.release.Q[st[y]] - r.release.Q[st[1054]]
            assert q in (3, 4)
            samples = r.flight(F, A, impulse * 3 / q)
            for x in r.STATIONS:
                assert (
                    r.first(samples, r.frame(edges, F, x))
                    == receipt()["arms"][arm]["readings"][str(x)]
                )


def test_conditioned_history_and_local_balance():
    edges, D, F, A = r.release.chart()
    inv = A.inv()
    events = json.loads(r.release.OUT.read_text())["events"]
    for name, (high, blocked) in r.ARMS.items():
        opened = events[name]["openings"]
        assert opened[0][0] == 1054
        means = []
        for moved in (False, True):
            avg = s.zeros(F.rows, 1)
            for reverse in (False, True):
                st, e = r.release.setup(edges, D, high, reverse, blocked)
                rows = [r.release.repair_terms(st[x], st[y]) for x, y in opened]
                for terms in product(*rows):
                    if bool(terms[0].flux) != moved:
                        continue
                    w = e.copy()
                    for (x, y), t in zip(opened, terms, strict=True):
                        r.release.put(w, edges, x, y, t.flux)
                    avg += w / 256
            means.append(avg)
        # Advance the two conditional means separately.
        p, live = means
        b0 = b1 = s.zeros(F.cols, 1)
        for n in (1, 2):
            b0 -= inv * F.T * p / 3
            b1 -= inv * F.T * live / 3
            u = live - p
            p = p + F * b0 / 3
            live = live + F * b1 / 3
            v = live - p
            b = b1 - b0
            assert all(
                sum(abs(z) for z in F[i, :]) == 2 for i in range(F.rows) if u[i] or v[i]
            )
            # Subtract allocated face energies. Check each of the 100 boundaries.
            before = b + inv * F.T * u / 3
            after = b - inv * F.T * v / 3
            half = s.Matrix([(y**2 - x**2) / 2 for x, y in zip(u, v, strict=True)])
            delta = abs(F).T * half + (A * b).multiply_elementwise(after - before)
            current = (u + v).multiply_elementwise(abs(F) * b) / 6
            assert not any(delta + F.T * current)
            for station, sensor in receipt()["receivers"].items():
                row = receipt()["arms"][name]["readings"][station]
                if n != row["first"]:
                    continue
                actual = []
                for y in sensor["peers"]:
                    x = int(station)
                    i = edges.index(tuple(sorted((x, y))))
                    actual.append(str(current[i] * (1 if x < y else -1)))
                assert actual == row["J"]


def test_precision():
    eps = 1e-5
    for arm in ("low", "high"):
        for row in receipt()["arms"][arm]["readings"].values():
            B = [float(s.Rational(z)) for z in row["B"]]
            E = [float(s.Rational(z)) for z in row["E"]]
            J = [float(s.Rational(z)) for z in row["J"]]
            limits = [
                (2 * eps / 6) * (abs(B[i] + B[(i + 1) % 3]) + abs(E[i]) + 2 * eps)
                for i in range(3)
            ]
            assert (
                degrees(asin(sqrt(sum(x * x for x in limits) / sum(x * x for x in J))))
                < 0.08
            )
