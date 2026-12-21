"""The return port and the sender's clock after a first remote choice."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import binom, hypergeom
from sympy import Rational

from ...receipts import same
from . import bridge, forced, generate as gen, endpoint

OUT = Path(__file__).with_suffix(".json")
DEADLINES = (1, 32, 128, 512)
HALF = (1, 2, 5, 9, 15, 19, 10, 14)
MIRROR = (4, 3, 7, 8, 16, 17, 11, 12)


def distances(A):
    d = np.where(A, 1, 100)
    np.fill_diagonal(d, 0)
    for i in range(len(A)):
        d = np.minimum(d, d[:, i, None] + d[None, i, :])
    assert (np.sort(d, axis=1) == np.repeat(np.arange(6), [1, 3, 6, 6, 3, 1])).all()
    return d


def mirror(A):
    flip = np.arange(20)
    for i, j in zip(HALF, MIRROR, strict=True):
        flip[i], flip[j] = j, i
    assert np.array_equal(A, A[flip][:, flip])
    for i in HALF:
        assert all(k == flip[i] for k in MIRROR if A[i, k])
    path = [14, 19, 5, 1, 0]
    assert set(path[:-1]) <= set(HALF) and all(A[i, j] for i, j in zip(path, path[1:]))
    return flip.tolist()


def static(adj):
    """Invert the measured contact response. No direction or time data are fitted."""
    A, _, _, green = bridge.predict(adj)
    a = np.array(A, int)
    d = distances(a)
    r = [Rational(n, 30) for n in (0, 19, 27, 32, 34, 35)]
    for i, j in np.ndindex(a.shape):
        assert green[i, i] + green[j, j] - 2 * green[i, j] == r[d[i, j]]

    def hit(start, j, h):
        return (r[d[start, j]] + r[1] - r[d[j, h]]) / 2

    for start in range(20):
        for h in adj[start]:
            for j in range(20):
                if j == start:
                    assert hit(start, j, h) == 0
                else:
                    assert 3 * hit(start, j, h) - sum(
                        hit(start, k, h) for k in adj[j]
                    ) == int(j == h)
    p = 1 / (3 * r[5])
    hi, lo = [hit(0, j, 1) for j in (14, 12)]
    assert hi == Rational(7, 20) and lo == Rational(3, 10)
    vals = [Rational(1, 3) + p * (x - Rational(1, 3)) for x in (hi, lo)]
    assert vals[0] - vals[1] == Rational(1, 70)
    return (
        a,
        d,
        dict(
            resistance=list(map(str, r)),
            visit=str(p),
            conditional=list(map(str, (hi, lo))),
            per_launch=list(map(str, vals)),
            reflection=mirror(a),
        ),
    )


def solve(A, start, B, j, scale):
    """Sum marked paths through first return. Block 0 ends on B's first departure.

    Block 1 counts after that departure. Returning directly from block 0
    is separated so a late score includes *all* misses as zero.
    """
    sites = [h for h in range(20) if h != start]
    ports = np.flatnonzero(A[start])
    n = len(sites)
    size = 2 * n
    adjacency = A[np.ix_(sites, sites)]
    jumps = np.kron(np.eye(2), adjacency)
    jumps[sites.index(B)] = 0
    jumps[sites.index(B), n + sites.index(j)] = 3
    mark = np.diag(np.tile(scale - A[sites, start], 2))
    hit = np.zeros((size, 6))
    initial = np.zeros(size)
    for k, h in enumerate(ports):
        i = sites.index(h)
        hit[i, k] = hit[n + i, 3 + k] = 1
        initial[i] = 1 / 3
    assert np.all(jumps.sum(1) + hit.sum(1) == 3)
    D = 3 * np.eye(size) - jumps
    total = initial @ np.linalg.solve(D, hit)
    assert abs(total.sum() - 1) < 1e-12
    inverse = np.linalg.inv(D + mark)
    first = inverse @ hit
    step = inverse @ mark
    acc = np.zeros(6)
    data = {}
    for t in range(1, max(DEADLINES) + 1):
        acc += initial @ first
        if t in DEADLINES:
            data[str(t)] = acc.copy()
        first = step @ first
    data["all"] = total
    return data


def check_rates(A):
    # Check that all three successful departures have equal mass and
    # only the returning payment itself counts on the emitter's list.
    _, group, kinds, side = gen.table()
    entries = np.arange(len(side))
    send = group[entries, side]
    receive = group[entries, 1 - side]
    for i in range(20):
        at_i = (group == i).any(axis=1)
        assert at_i.sum() == 165
        for h in range(20):
            if h == i:
                continue
            leave = (kinds == "reserve") & (send == h)
            assert leave.sum() == 6 and (leave & at_i).sum() == 2 * A[i, h]
            assert np.array_equal(np.bincount(receive[leave], minlength=20), 2 * A[h])
    return {"ready": 165 / (2 * gen.Q), "questions": 165 / (2 * gen.Q * gen.P)}


def cases(A, d, scale, distance, start):
    B = int(np.flatnonzero(d[start] == distance)[0])
    ports = np.flatnonzero(A[start])
    js = np.flatnonzero(A[B])
    if distance == 2:
        js = sorted(js, key=lambda j: d[start, j])
        assert [d[start, j] for j in js] == [1, 2, 3]
        h = int(js[0])
    else:
        h = int(ports[0])
        js = sorted(js, key=lambda j: d[h, j])
        assert [d[h, j] for j in js] == [3, 3, 5]
    k = list(ports).index(h)
    trials = [solve(A, start, B, j, scale) for j in js]
    result = {}
    for clock in trials[0]:
        table = np.stack([u[clock] for u in trials])
        assert np.ptp(table[:, :3], axis=0).max() < 2e-14
        hit = table[:, 3:]
        if distance == 5:
            assert np.ptp(hit.sum(1)) < 1e-11 * hit.max()
            long = d[np.ix_(js, ports)] == 5
            assert (
                np.ptp(hit[long]) < 1e-11 * hit.max()
                and np.ptp(hit[~long]) < 1e-11 * hit.max()
            )
            assert hit[0, k] > hit[2, k]
        result[clock] = dict(
            via=hit[:, k].tolist(),
            avoiding=float(table[0, k]),
            all_ports=hit.sum(1).tolist(),
            contrast=float(hit[0, k] - hit[2, k]),
        )
    return result


def first_tick(A, scale_is_ticks):
    """Independent first-mark calculation in 128-bit ball arithmetic."""
    from flint import arb, arb_mat, ctx

    with ctx.workprec(128):
        assert gen.law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and gen.law.BETA == 1 / 16
        p = ((arb(5).sqrt() - 3) / 32).exp()
        q = p * (-arb(1) / 32).exp()
        rate = 165 / (2 * q * (1 if scale_is_ticks else p))
        assert rate < 90
        mat = arb_mat(
            [
                [
                    (3 + rate - int(A[0, i]) if i == j else -int(A[i, j]))
                    for j in range(1, 20)
                ]
                for i in range(1, 20)
            ]
        )
        # Give zero credit to paths returning before hitting 13. The remaining
        # return probability factors at the first 13 visit, prior to its turn.
        arrivals = mat.inv()
        into = sum(arrivals[h - 1, 12] for h in (1, 4, 6)) / (3 * arrivals[12, 12])
        assert into > 0
        diff = into * (3 / (3 + rate)) * (arrivals[13, 0] - arrivals[11, 0])
        assert diff > arb(6) / 94**9
        assert 1 < diff * 10**17 < 2
        quote = round(float(diff * 10**17), 11)
        assert abs(diff * 10**17 - quote) < arb(1) / 10**11
        return quote


def direct(A, d):
    """Check symmetries and the reflection argument at the sender."""
    # Threefold rotation about 0--13, recovered from distance triples
    # to the three nearest neighbours of 0.
    ports = (1, 4, 6)
    labels = [tuple(row[list(ports)]) for row in d]
    assert len(set(labels)) == 20
    perm = [labels.index((b, c, a)) for a, b, c in labels]
    assert perm[0] == 0 and perm[13] == 13 and np.array_equal(A, A[perm][:, perm])
    assert {perm[j] for j in (12, 14, 18)} == {12, 14, 18} and perm[12] != 12
    assert np.linalg.matrix_power(A, 5)[0, 13] == 6
    assert sorted(np.flatnonzero(A[13]).tolist()) == [12, 14, 18]
    assert sorted(np.flatnonzero(A[0]).tolist()) == list(ports)
    table = {}
    for label in ("ready", "questions"):
        table[label] = first_tick(A, label == "ready")
    return table


def archive(record, d, near, far):
    rows, checks = record["rows"], record["near"]
    m = len(rows)
    arrived = opposite = 0
    table = np.zeros((3, 3), int)
    for (i, B, j, h, n, k), (b, t) in zip(rows, checks, strict=True):
        assert (
            n <= k
            and d[i, h] == 1
            and d[i, B] == 5
            and b == np.flatnonzero(d[i] == 2)[0]
        )
        if j != -1:
            arrived += 1
            assert d[j, B] == 1 and d[j, h] in (3, 5)
            opposite += int(d[j, h] == 5)
        if t != -1:
            assert d[b, t] == 1
            arm = d[i, t] - 1
            table[arm, 0] += 1
            table[arm, 1] += int(d[b, h] == 1)
            table[arm, 2] += int(d[b, h] == 1 and n < 32)
    expected = np.column_stack(
        [np.array(near[key]["via"]) * m / 3 for key in ("all", "32")]
    )
    p = near["all"]["all_ports"][0]
    assert abs(p - 10 / 27) < 1e-12
    rates = expected * 3 / (p * m)
    assert (
        np.all(rates[0] > rates[1:])
        and np.max(abs(near["all"]["contrast"] - (rates[0, 0] - rates[2, 0]) * p))
        < 1e-12
    )
    hits = table[0, 1]
    count = table[0, 0]
    pooled = sum(table[:, 1]) / sum(table[:, 0])
    # Fixed-margin exact probability if inward and both alternatives
    # have the same chance of returning at the selected port.
    prob = hypergeom.sf(hits - 1, int(table[:, 0].sum()), int(table[:, 1].sum()), count)
    return dict(
        trials=m,
        far=dict(
            visited=arrived,
            opposite=opposite,
            null_tail=float(binom.cdf(opposite, arrived, 1 / 3)),
            prediction=0.3,
            expected_first_tick=float(m * np.mean(far["1"]["all_ports"])),
        ),
        near=dict(
            rows=table.tolist(),
            expected_per_all=expected.tolist(),
            given_visit_and_arm=rates.tolist(),
            pooled=float(pooled),
            null_tail=float(prob),
        ),
    )


def collect(record=None, adj=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if adj is None:
        adj = forced.verify()["neighbours"]
    A, d, fixed = static(adj)
    scales = check_rates(A)
    tests = {}
    for label, s in scales.items():
        tests[label] = {}
        for dist in (2, 5):
            ref = cases(A, d, s, dist, 0)
            for start in gen.STARTS:
                compare = cases(A, d, s, dist, start)
                for t, trial in compare.items():
                    for key, val in trial.items():
                        np.testing.assert_allclose(val, ref[t][key], rtol=2e-11, atol=0)
            tests[label][str(dist)] = ref
    small = direct(A, d)
    for key, ref in small.items():
        assert abs(1e17 * tests[key]["5"]["1"]["contrast"] - ref) < 1e-11
    ready = tests["ready"]
    assert abs(ready["5"]["all"]["contrast"] - 1 / 70) < 1e-14
    counts = archive(record or endpoint.verify(), d, ready["2"], ready["5"])
    return dict(
        static=fixed,
        first_scaled_by_1e17=small,
        scales=scales,
        tests=tests,
        archive=counts,
    )


def verify(record=None, adj=None):
    result = collect(record, adj)
    stored = json.loads(OUT.read_text())
    if not same(result, stored):
        raise ValueError("Return response changed")
    for label, groups in result["tests"].items():
        for group, deadlines in groups.items():
            for t, row in deadlines.items():
                for key, val in row.items():
                    np.testing.assert_allclose(
                        stored["tests"][label][group][t][key], val, rtol=2e-11, atol=0
                    )
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["archive"])
