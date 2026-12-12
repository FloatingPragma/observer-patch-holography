"""Resolve opposite-partner work from balanced calibration copies alone."""

from fractions import Fraction as F
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

from ....electric import swap_term
from ..paired_mass import pair

HERE = Path(__file__).resolve().parent
UNIT = 10**12
N = 80
ACTIVE = [2, 12, 19, 22, 45, 56, 62, 63, 68, 71]


def report(x):
    return int(round(x * UNIT))


def readings(matrix, den):
    return {k: report(F(int(v), den)) for k, v in matrix.items()}


def calibrate(responses):
    # Circulant inverse on centred rows. Check the inverse by multiplication.
    seed = np.zeros(N, object)
    seed[0] = -3
    seed[[1, 3, 9]] = 1
    Q = np.array([np.roll(seed, i) for i in range(N)])
    assert np.all(Q[:, 10] * Q[:, 29] == 0)
    observed = Q @ responses
    assert np.all(observed.sum(0) == 0)
    m = sp.Matrix(Q + 1)
    rhs = sp.ones(N, 1) * -1
    rhs[0] += N
    column = m.inv(method="DM") * rhs
    scale = int(sp.ilcm(*(v.q for v in column))) * N
    c = np.array([int(v * scale / N) for v in column], object)
    inv = np.stack([np.roll(c, i) for i in range(N)], axis=1)
    assert np.array_equal(inv @ Q * N, scale * (N * np.eye(N, dtype=object) - 1))
    assert np.max(np.abs(inv).sum(1)) < 2 * scale
    assert np.max(np.abs(inv[:, :-1] - inv[:, -1:]).sum(1)) < 24 * scale
    raw = N * inv @ observed
    assert np.all(raw % scale == 0)
    return raw // scale


def peak_center(gram):
    # The proposed active set is exploratory. All dual checks are exact.
    K = sp.Matrix(gram[np.ix_(ACTIVE, ACTIVE)])
    m = len(ACTIVE)
    block = (2 * K).row_join(sp.ones(m, 1)).col_join(sp.ones(1, m + 1))
    block[m, m] = 0
    sol = block.inv(method="DM") * sp.Matrix([*K.diagonal(), 1])
    weights = np.zeros(N, object)
    scale = int(sp.ilcm(*(v.q for v in sol[:m])))
    weights[ACTIVE] = [int(w * scale) for w in sol[:m]]
    assert weights.sum() == scale and min(weights[ACTIVE]) > 0
    delta = gram.diagonal() * scale - 2 * gram @ weights
    assert np.flatnonzero(delta == delta.max()).tolist() == ACTIVE
    return weights, scale


def run(mounted=False):
    data, graph = pair.support.source(mounted)
    meter = pair.measure.Meter(graph)
    den = int(meter.den)
    edges = sorted(graph.edges)
    inc = np.array(
        [[int(k == i) - int(k == j) for i, j in edges] for k in range(N)], object
    )
    L = inc @ inc.T
    response = meter.exact @ inc
    centered = calibrate(response)
    assert np.all(centered.sum(0) == 0)
    assert np.array_equal(centered @ inc.T, den * (N * np.eye(N, dtype=object) - 1))
    gram = centered @ centered.T
    assert np.max(gram.diagonal()) < 4 * (N * den) ** 2
    peak = peak_center(gram)
    anchors = {}
    for name, (weights, scale) in {
        "mean": (np.ones(N, object), N),
        "peak": peak,
        "template": (np.isin(np.arange(N), pair.B).astype(object) * 1, 9),
    }.items():
        T = scale * centered - weights @ centered
        d = scale * den * N
        dots = T @ T.T
        assert max(dots.diagonal()) < 4 * d**2
        station = dots.diagonal() * 9
        anchors[name] = dict(
            average=report(F(int(sum(station)), N * 18 * d**2)),
            maximum=report(F(int(max(station)), 18 * d**2)),
            penalty=report(F(int(weights @ gram @ weights), 2 * d**2)),
            layouts={},
        )
        for sites in (pair.measure.END, pair.measure.NEUTRAL):
            A = list(sites[:-1])
            key = str(sites[-1])
            stats = {}
            gaps = []
            for sector, label in enumerate(["neutral", "positive"]):
                w = np.array(list(pair.support.sharp_words(sector)), object)[:, :9]
                y, v, stars = map(np.array, zip(*(pair.encode(graph, L, q) for q in w)))
                assert np.all(y[:, A] == 0)
                a = w @ T[A]
                b = v @ T
                # Sign reversal at the same template sites leaves the assigned work.
                assert np.array_equal(b, -w @ T[pair.B])
                actual_x = w @ response[A]
                actual_y = y @ response
                corrected_y = actual_y + den * inc[stars].sum(axis=1)
                offset = a - N * scale * actual_x
                assert np.all(offset == offset[0])
                assert np.all(b - N * scale * corrected_y == -offset[0])

                def square(x):
                    return (x * x).sum(axis=1)

                # The two banks are independent. Check every pairing.
                cross = 2 * a @ b.T
                predicted = square(a)[:, None] + square(b)[None, :] + cross
                bills = (
                    square(actual_x)[:, None]
                    + square(actual_y)[None, :]
                    + 2 * actual_x @ actual_y.T
                )
                star = 15 + 6 * sector
                assert np.array_equal(predicted + star * d**2, bills * (scale * N) ** 2)
                assert max(square(a)) < 81 * d**2 and max(square(b)) < 81 * d**2
                # A contrast directly witnessed without choosing a centre.
                rectangle = 2 * (a[31] - a[24]) @ (b[31] - b[24])
                measured = bills[31, 31] + bills[24, 24] - bills[24, 31] - bills[31, 24]
                assert measured * (scale * N) ** 2 == rectangle != 0
                norm = 18 * d**2 * len(w)
                stats[label] = readings(
                    dict(
                        rectangle=rectangle * len(w),
                        body=square(a).sum(),
                        opposite=square(b).sum(),
                        interaction=cross.trace(),
                        corrected=predicted.trace(),
                        raw=bills.trace() * (scale * N) ** 2,
                    ),
                    norm,
                )
                gaps.append(F(int(square(a).sum()), norm))
                if sector:
                    fluct = F(int(square(9 * a - a.sum(axis=0) // 9).sum()), 81 * norm)
                    assert np.all(a.sum(axis=0) % 9 == 0)
                    stats["fluctuation"] = report(fluct)
                    i, j = edges.index((10, 11)), 31
                    assert w[j, 3:5].tolist() == [-3, 1]
                    change = swap_term(5, 1).flux
                    assert change == 4
                    shots = []
                    for k in (24, 31):
                        E = actual_x[j] + actual_y[k]
                        after = E.copy()
                        after[i] += change * den
                        work = F(int(after @ after - E @ E), 18 * den**2)
                        single = F(int(2 * change * a[j, i] + change**2 * d), 18 * d)
                        other = F(int(change * b[k, i]), 9 * d)
                        assert single + other == work
                        shots.append(
                            dict(
                                partner=k,
                                whole=report(work),
                                from_body=report(single),
                                from_partner=report(other),
                            )
                        )
                    assert shots[0]["whole"] < 0 < shots[1]["whole"]
                    stats["exchange"] = shots
                    # Insert q10 q29/100 into the complete work meter only.
                    # It vanishes on every cyclic calibration opening.
                    shift = F(int((w[31, 3] - w[24, 3]) * (y[31, 29] - y[24, 29])), 100)
                    assert shift == F(3, 25)
                    stats["inserted"] = dict(
                        rectangle=report(F(int(rectangle), 18 * d**2) + shift),
                        exchange=[
                            shot["whole"]
                            + report(F(int(change * y[shot["partner"], 29]), 100))
                            for shot in shots
                        ],
                    )
            gap = gaps[0] - gaps[1]
            assert (gap > 0) == (name == "mean")
            stats["gap"] = report(gap)
            if name == "mean":
                variance_gap = gaps[0] - fluct
                steady = gaps[1] - fluct
                # Smallest increase in the mean station price that permits a tie.
                assert variance_gap > steady > 0
                radius = sp.sqrt(variance_gap) - sp.sqrt(steady)
                stats["critical_penalty"] = int(sp.floor(radius**2 * UNIT))
            anchors[name]["layouts"][key] = stats
    weights, scale = peak
    return dict(
        release=data["release"],
        manifest_sha256=data["level1_manifest_sha256"],
        archive_sha256=data["sphere_sha256"],
        input_sha256=pair.support.HASH,
        unit=UNIT,
        exposures=N,
        pairs_per_layout=2 * 81**2,
        active=ACTIVE,
        peak_weights=[report(F(int(weights[i]), scale)) for i in ACTIVE],
        anchors=anchors,
    )


if __name__ == "__main__":
    result = run("--archive" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == result
    for label, a in result["anchors"].items():
        print(label, [x["gap"] / UNIT for x in a["layouts"].values()])
