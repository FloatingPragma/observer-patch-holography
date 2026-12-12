"""Match local stops to ages and run a two-mark clock at the colour hand."""

from fractions import Fraction as Q
import json
from math import isqrt, pi, sqrt
from pathlib import Path

import numpy as np

from . import records as r
from ..sender import read as sender
from .......horizon_response.normalization import incidence as inc

HERE = Path(__file__).resolve().parent
ball = inc.ball


def stops(data):
    # Reading the tag stops the local experiment.
    age_data = json.loads((sender.HERE / "record.json").read_bytes())
    age = age_data["source"][1]
    received = json.loads((r.recurrence.HERE / "record.json").read_bytes())
    assert age_data["recurrence_sha256"] == r.digest(r.recurrence.HERE / "record.json")
    assert age["owners"] == [r.SOURCE, r.OTHER]
    edges, _, C = sender.ground.setup()
    trigger = []
    for owner, tags in r.EVENTS.items():
        book = data["journals"][str(owner)]
        seen = {owner}
        idx = {r.SOURCE: 71, r.NEAR: 51, r.FAR: 1}[owner]
        orient = 1 if edges[idx][0] == owner else -1
        assert owner in edges[idx]
        e = np.zeros(193, dtype=np.int64)
        e[71] = -3
        q = np.zeros(27, dtype=np.int64)
        unit = 1
        for count, page in enumerate(book["commits"], 1):
            fresh = {a for a, *_ in page}
            assert fresh and fresh.isdisjoint(seen)
            seen.update(fresh)
            # The joint follow-up uses c3. No advance is charged to a re-read.
            parked = Q(int(orient * e[idx]), unit)
            q = 9 * q - C.T @ e
            e = 9 * e + C @ q
            unit *= 9
            for tag in tags:
                if tag in fresh:
                    trigger.append(
                        dict(
                            owner=owner,
                            tag=tag,
                            commits=count,
                            new_origins=len(fresh),
                            outward_change=str(Q(int(orient * e[idx]), unit)),
                            missed_last_step=str(parked),
                        )
                    )
    assert [s["outward_change"] for s in trigger] == [
        t["shift"] for t in age["tests"]
    ] + ["1/27", "1/243"]
    assert all(s["missed_last_step"] != s["outward_change"] for s in trigger)
    assert [s["owner"] for s in trigger] == [r.SOURCE, r.SOURCE, r.NEAR, r.FAR]
    assert [s["commits"] for s in trigger[:2]] == [t["age"] for t in age["tests"]]
    for row, clock in zip(trigger[2:], received["hands"], strict=True):
        assert row["owner"] == clock["owner"]
        recorded = next(c for c in received["contacts"] if row["owner"] in c["pair"])
        assert row["commits"] == clock["count"] == recorded["age"]
        lo, hi = map(Q, clock["exposures_without_action_unit"])
        assert row["commits"] - 1 < lo < clock["count"] < hi < row["commits"] + 1
    return trigger


def sample(g):
    # Align the measured frames from the same sign tomography as the first hand.
    terms = [ball.IDENTITY, *ball.PAULI]
    w = g.ravel()
    rho = np.outer(w, w.conj())
    recovered = np.zeros((4, 4), complex)
    for u in terms:
        for v in terms:
            obs = np.kron(u, v)
            recovered += np.trace(rho @ obs).real * obs / 4
    eigen, axes = np.linalg.eigh(recovered)
    assert abs(eigen[-1] - 1) < 1e-12
    measured = axes[:, -1].reshape(2, 2)
    left, _, right = np.linalg.svd(measured)
    return left.conj().T @ measured @ right.conj().T @ np.array([[0, 1], [1j, 0]])


def turns(g, path, d, h, skip=None):
    # Persist k between visits. Trace each fresh pair after its visit.
    w = np.kron(ball.exchange(h), np.eye(2))
    arms = []
    for t in (-d, d):
        q = ball.exchange(t) @ sample(g).ravel()
        arms.append(np.outer(q, q.conj()))
    probes = None
    marks = {}
    for tag in path:
        if tag == r.OTHER:
            probes = [np.ones((2, 2)) / 2 for _ in arms]
        elif probes is not None and tag != skip:
            for i, p in enumerate(probes):
                after = w @ np.kron(p, arms[i]) @ w.conj().T
                probes[i] = np.trace(after.reshape(2, 4, 2, 4), axis1=1, axis2=3)
        if tag in (r.OTHER, r.NEAR, r.FAR):
            signs = [ball.signs(p) for p in probes]
            marks[tag] = [complex(x, -y) for x, y, _ in signs]
    out = []
    for i, j in ((r.OTHER, r.NEAR), (r.NEAR, r.FAR)):
        n = path.index(j) - path.index(i)
        angles = [
            float(np.angle(v / u)) / n for u, v in zip(marks[i], marks[j], strict=True)
        ]
        raw = angles[0] - angles[1]
        gap = float(np.tan(angles[0]) - np.tan(angles[1]))
        out.append((raw, gap))
    return out, marks


def decode(mark, one):
    # No epoch or timestamp. Determine exposures from endpoint quadratures.
    return [
        n
        for n in range(6)
        if max(abs(z - u**n) for z, u in zip(mark, one, strict=True)) < 0.002
    ]


def interval(reverse):
    # Monotone atan on all arguments. Enclose radicals by adjacent rationals.
    def atan(x):
        q = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(17))
        return q - abs(x) ** 35 / 35, q + abs(x) ** 35 / 35

    def bound(x, y, k):
        den = 10**10
        n = isqrt(k * den**2)
        low, u = sorted([x + y * Q(i, den) for i in [n, n + 1]])
        assert -1 < low < u < 1
        return atan(low)[0], atan(u)[1]

    z = 0 if reverse else Q(1, 6)
    factor = 2 if reverse else 1
    a, b = bound(0, Q(factor, 6), 3)
    c, d = bound(z, Q(factor, 9), 6)
    e, f = bound(z, -Q(factor, 9), 6)
    return ((c - f) / (2 * b)) ** 2, ((d - e) / (2 * a)) ** 2


def trials(path):
    origin = inc.rec.START
    branch, _, p, _ = inc.step(origin, "O", "B")
    assert p == inc.Q(3, 4)
    pair = branch / sqrt(float(p))
    result = []
    for d, h in [(ball.D, ball.H), (pi / 6, pi / 3), (pi / 2, pi / 3)]:
        central, first = turns(origin, path, d, h)
        interior, second = turns(pair, path, d, h)
        for g, panel in [(origin, central), (pair, interior)]:
            np.testing.assert_allclose(panel[0], panel[1], rtol=0, atol=2e-14)
            check = ball.twin(sample(g), n=1, d=d, h=h)[1]
            assert abs(panel[0][0] - check) < 1e-12
        ratio = (interior[0][0] / central[0][0]) ** 2
        corrected = (interior[0][1] / central[0][1]) ** 2
        assert abs(corrected - 8 / 9) < 1e-13
        for g, marks in [(origin, first), (pair, second)]:
            _, _, left, right = ball.twin(sample(g), n=1, d=d, h=h)
            one = [complex(s[0], -s[1]) for s in [left[0], right[0]]]
            assert decode(marks[r.NEAR], one) == [2] and decode(marks[r.FAR], one) == [
                5
            ]
            assert all(abs(z) > 0.23 for u in marks.values() for z in u)
        if h == pi / 3:
            lo, hi = interval(d == pi / 2)
            assert float(lo) - 1e-12 < ratio < float(hi) + 1e-12
            assert (hi < Q(8, 9)) == (d == pi / 6) and (lo > Q(8, 9)) == (d == pi / 2)

        def readout(marks):
            return [
                [[round(z.real, 12), round(z.imag, 12)] for z in marks[u]]
                for u in (r.NEAR, r.FAR)
            ]

        result.append(
            dict(
                d=round(d, 12),
                h=round(h, 12),
                O=readout(first),
                B=readout(second),
                O_phase_per_commit=round(central[0][0], 12),
                B_phase_per_commit=round(interior[0][0], 12),
                squared_phase_ratio=round(ratio, 12),
                squared_tangent_ratio=round(corrected, 12),
            )
        )
    return result


def measure():
    witness = json.loads(r.FILE.read_bytes())
    data = r.native(witness)
    marks = inc.read()
    assert marks == json.loads((inc.HERE / "lines.json").read_bytes())
    assert marks["sites"][:2] == [r.HAND, r.ROOT]
    assert marks["manifests"][witness["run"]] == witness["manifest_sha256"]
    assert witness["ports_sha256"] == r.digest(r.pilot.mv.r.PORTS)
    tags = data["path"]
    gates = stops(data)
    assert [tags.index(x) for x in r.TAGS] == [43, 44, 46, 49]
    return dict(
        release=witness["release"],
        run=witness["run"],
        manifest_sha256=witness["manifest_sha256"],
        native_sha256=r.digest(r.FILE),
        sender_sha256=r.digest(sender.HERE / "record.json"),
        marks_sha256=r.digest(inc.HERE / "lines.json"),
        **data,
        stops=gates,
        hand=trials(tags),
    )


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
