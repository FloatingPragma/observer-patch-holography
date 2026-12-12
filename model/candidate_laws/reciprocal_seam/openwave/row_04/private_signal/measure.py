"""Test a private launch when every transit age is public."""

from itertools import product
from math import asin, cos, exp, expm1, pi, sinh, sqrt
from pathlib import Path
import json
import sys

import networkx as nx
import numpy as np

from ..ordinary_signal import measure as base

HERE = Path(__file__).resolve().parent
WAITS = (*base.AGES, max(base.AGES) + 1)
EPS = 8e-8
SLOTS = base.SLOTS


def launches(chart):
    g = nx.Graph(chart.seams)

    def ready(x):
        return {tuple(sorted(t)) for t in g.edges if {x[t[0]], x[t[1]]} == {0, 6}}

    for bit in [0, 1]:
        x = np.zeros(80, int)
        x[list(base.tags.TIPS)] = 1
        x[[[32, 70][bit], 17]] = 6
        assert ready(x) == set(base.tags.BIRTH)
        for pair, other in (base.tags.BIRTH, base.tags.BIRTH[::-1]):
            seen = np.zeros((2, 2))
            for a, b in product(
                base.repair_terms(*x[list(pair)]), base.repair_terms(*x[list(other)])
            ):
                z = x.copy()
                z[list(pair)] = a.left, a.right
                assert ready(z) == {other}
                z[list(other)] = b.left, b.right
                assert not ready(z)
                location = int(z[70] == 5)
                assert (a if pair[0] == 32 else b).flux == 3 * (location - bit)
                seen[location, int(z[19] == 5)] += float(
                    abs(a.amplitude * b.amplitude) ** 2
                )
            assert (seen == 0.25).all()


def bound(distance, eps=EPS):
    """Squared separation, upper error per unselected source bit."""
    c = exp(-distance / 2)
    # At fixed charge location, each input score <= 2 eps.
    c_lower = max(0, c - 4 * sqrt(eps))
    relay = distance * c_lower**2 / 4
    # Two exact target inputs to actual channel, after errors on both ends.
    b = 16 * eps
    leakage = (sqrt(1 - c * c) * sqrt(2 * b) / c + b / (2 * c) + b) / (1 - c)
    return c, relay, leakage


def read(P, w, y, delta, offset, h, M):
    # y is trace per full write. offset is the signed private addition.
    L = np.eye(len(w)) - np.outer(y, w) / delta
    W = L.T @ P @ L
    linear = -2 * L.T @ P @ offset
    value = (np.sum(W * M) + linear @ h + offset @ P @ offset - 52) / 4
    return value, np.abs(W).sum() + np.abs(linear).sum()


def experiment(field, source, receiver, delta, kick):
    a = 3 * field.write[:, source]
    f = field.field[receiver]
    A = f * field.phase[None, :] ** SLOTS[:, None]
    G, w, P = base.design(A)
    K = A @ A.conj().T
    b = -1j * kick * field.field[source] / 18
    # Orientation uses only natural writes. Both kicks use the first orientation.
    d = np.array([-b, b]) if kick else np.array([a * 0, -a])
    distance = np.linalg.norm(d[0] - d[1]) ** 2
    c, relay, leak = bound(distance)
    m = sqrt(1 - c * c)
    i, j = np.triu_indices(len(A), 1)
    single = np.arange(len(A))
    records = []
    posterior = []
    forgery = []
    for n in WAITS:
        rot = field.phase**n
        y = 2 * (A @ (rot * a)).real
        assert abs(y @ P @ y / 4 - np.linalg.norm(a) ** 2) < 1e-10
        scores = []
        for shift in d:
            h0 = 2 * (A @ (rot * shift)).real

            def receiver_score(packet):
                x = delta * np.arange(2)[:, None] + 2 * ((A @ packet.T).T).real
                # Two independent immediate readouts. First variances
                # use separate trials, with the known unit noise removed.
                M = np.zeros_like(G)
                for row in x:
                    variance = base.meter_pair(K, row, single, single)[2]
                    M[single, single] += (variance - 1 + row**2) / 2
                    M[i, j] += base.meter_pair(K, row, i, j)[4] / 2
                M[j, i] = M[i, j]
                h = x.mean(0)
                assert abs(w @ h - delta / 2) < 1e-10
                value, weight = read(P, w, y, delta, h0, h.round(12), M.round(12))
                actual = np.linalg.norm(packet - target) ** 2 / 2
                assert abs(value - actual) < 1e-9 and weight < 30000
                return value, weight, h[0]

            launch = np.array([shift, shift + a])
            target = launch * rot
            value, weight, first = receiver_score(target)
            stopped = receiver_score(launch)[0]
            late = receiver_score(target * field.phase)[0]
            loss = receiver_score(target / sqrt(2))[0]
            midpoint = receiver_score(target + rot * (d.mean(0) - shift))[0]
            assert abs(midpoint - distance / 4) < 1e-9
            # Use both outcomes with their true probabilities. Gain 1/m
            # matches even the entire conditional first-moment trace.
            centre = target + rot * (d.mean(0) - shift)
            prob = np.array([(1 + m) / 2, (1 - m) / 2])
            for gain, results in ((m, posterior), (1 / m, forgery)):
                proposals = [centre + r * gain * (target - centre) for r in (1, -1)]
                if gain == 1 / m:
                    np.testing.assert_allclose(
                        np.einsum("k,kij->ij", prob, proposals),
                        target,
                        atol=1e-12,
                        rtol=0,
                    )
                results.append(prob @ [receiver_score(p)[0] for p in proposals])
            scores.append([value, weight, first, stopped, late, loss])
        u, v = np.asarray(scores)
        assert max(abs(u[0]), abs(v[0])) < 1e-9
        records.append(
            [
                n,
                base.rd(u[0]),
                base.rd(v[0]),
                base.rd(max(u[1], v[1])),
                base.rd(v[2] - u[2]),
                *[base.rd(x) for x in (v[3:] + u[3:]) / 2],
            ]
        )
    optimum = distance * c * c / 4
    assert max(abs(np.array(posterior) - optimum)) < 1e-9
    assert max(abs(np.array(forgery) - optimum / m**2)) < 1e-9
    s = distance / 4 if kick else distance
    ans = dict(
        actual_one=base.rd(s * exp(-s) / (1 if kick else 2)),
        matched_means=base.rd(optimum / m**2),
        kick=kick,
        distance=base.rd(distance),
        overlap=base.rd(c),
        relay_lower=base.rd(relay - 1e-9),
        relay_exact=base.rd(distance * c * c / 4),
        relay_error=base.rd((1 - m) / 2),
        midpoint=base.rd(distance / 4),
        qubit_loss_upper=base.rd(leak + 1e-9),
        rows=records,
    )
    p = s / sinh(s) if kick else s / expm1(s)
    angle = 2 * asin(sqrt(1 - p)) + asin(sqrt(leak))
    assert angle < pi / 2
    ans.update(
        span_one=base.rd(p),
        exact_minimum=base.rd((2 * p - 1) ** 2),
        one_transfer_lower=base.rd(cos(angle) ** 2 - 1e-9),
    )
    return ans


def run(mounted=False):
    src = base.local.src
    t, c, area, D, _, sha = src.chart(1, mounted)
    prev = base.HERE / "result.json"
    prior = json.loads(prev.read_bytes())
    assert sha == prior["archive_sha256"] and prior["manifest_sha256"] == src.PINS[0]
    launches(t)
    f = base.local.Field(c.toarray(), area, t.seams, 1)
    x, y = [t.seams.index(k) for k in base.tags.BIRTH]
    j = t.seams.index(base.local.PAIR)
    D = D.toarray()
    grad = D.T @ np.linalg.pinv(D @ D.T) @ D
    assert abs(grad[j, y]) < 1e-11 and not c.getrow(y).nnz
    delta = 3 * grad[j, x]
    assert base.rd(delta) == prior["static_difference"]
    return dict(
        release=prior["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        prior_sha256=src.digest(prev),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        openings=prior["birth"],
        receiver=prior["receiver"],
        delta=base.rd(delta),
        moment_error=base.EPS,
        score_upper=EPS,
        fields=[
            "age",
            "score_0",
            "score_1",
            "weight",
            "first_difference",
            "stopped",
            "one_late",
            "half_power",
        ],
        trials=[experiment(f, x, j, delta, k) for k in (0, 1, 3)],
    )


if __name__ == "__main__":
    result = run("--archive" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(file.read_bytes()) == result
    for row in result["trials"]:
        print({k: v for k, v in row.items() if k != "rows"})
