"""Can the source's own count through payment determine the direction law?"""

import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import current, paid_launch

RECEIPT = Path(__file__).with_suffix(".json")
ACTIVE = (0, 4, 6)
TARGETS = (1, 4, 6)
DISCOUNTS = (95, 97, 99)
S = 2**96
DEN = 100 * S**3
GROUPS = ((4, 6), (0, 4), (0, 6))


def product(x, y, op):
    """Exact Gaussian integer product with the given bilinear real operation."""
    a, b = x
    c, d = y
    return np.stack((op(a, c) - op(b, d), op(a, d) + op(b, c)))


def tensor(a, b):
    return product(a, b, np.kron)


def coordinates(x):
    return np.stack([x, np.zeros_like(x)])


def fixed(iv, values):
    def entry(z):
        n = int(z.mid * S)
        assert abs(z * S - n) < 2
        return n

    return np.stack(
        [
            np.vectorize(lambda z: entry(z.real), otypes=[object])(values),
            np.vectorize(lambda z: entry(z.imag), otypes=[object])(values),
        ]
    )


def floats(v, scale):
    return (v[0].astype(float) + 1j * v[1].astype(float)) / scale


def parameters(phases):
    turns = current.frame()[0]
    iv = turns[0, 1][0, 0].ctx
    d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3) / 16)

    def dual(v):
        conj = np.vectorize(lambda t: iv.mpc(t.real, -t.imag), otypes=[object])(v.T)
        return np.kron(conj, v.T)

    def blocks(q):
        prices = [(iv.mpf(q) / 2 - j) / 16 for j in (0, 1, 1)]
        p = [iv.exp(-x) for x in prices]
        r = np.diag(
            [iv.sqrt(v) * iv.exp(iv.mpc(0, x * int(phases))) for x, v in zip(prices, p)]
        )
        w = np.diag([iv.sqrt(1 - v) for v in p])
        a, b = np.diag(dual(r)), np.diag(dual(w))
        return dict(
            ready=fixed(iv, a),
            wait=fixed(iv, b),
            total=fixed(iv, a + b),
        ) | {
            (port, sign): fixed(iv, dual(u[:3, :3] @ r))
            for (port, sign), u in turns.items()
        }

    other = blocks(6)
    return iv, fixed(iv, np.array([d])), {0: blocks(7), 4: other, 6: other}


def assemble(sim, phases):
    """Unnormalized proposal weights out of 1200. Split the unpaid maps by 0's reply."""
    iv, d, local = parameters(phases)
    vector = coordinates(np.full(9, S, dtype=object))
    one = coordinates(np.eye(9, dtype=object) * S)
    unit = coordinates(np.full(729, S**3, dtype=object))
    diag = np.zeros((3, 2, 729), dtype=object)
    banks = np.zeros((3, 2, 81, 81), dtype=object)
    pay = np.zeros((3, 2, 729), dtype=object)

    def plain(actors, key):
        a, b, c = [
            local[h][key if h == 0 else "total"] if h in actors else vector
            for h in ACTIVE
        ]
        return tensor(a, tensor(b, c))

    for sets, mass in ((sim.face_homes, 25), (sim.mesh.pair, 30)):
        for actors in sets:
            if 0 in actors:
                diag[1] += mass * plain(actors, "wait")
                diag[2] += mass * plain(actors, "ready")
            else:
                diag[0] += mass * plain(actors, "total")

    for edge, port in zip(sim.mesh.pair, sim.mesh.port, strict=True):
        here = [h for h in ACTIVE if h in edge]
        if not here:
            continue
        # Replace the plain both-ready load by its two opposed turns.
        group = 0 if 0 not in here else (2 if 6 in here else 1)
        both = [local[h]["ready"] if h in here else vector for h in ACTIVE]
        if len(here) == 1:
            both[ACTIVE.index(next(h for h in ACTIVE if h not in here))] = np.repeat(
                d, 9, axis=1
            )
        admitted = tensor(both[0], tensor(both[1], both[2]))
        diag[2 if 0 in here else 0] -= 26 * admitted
        if 0 in here:
            diag[2] -= 2 * admitted
            pay[TARGETS.index(int(sum(edge)))] = 2 * admitted
        for sign in (1, -1):
            factors = [
                local[h][port, sign if h == edge[0] else -sign] if h in here else one
                for h in GROUPS[group]
            ]
            turn = tensor(*factors)
            if len(here) == 1:
                turn = turn * d[0, 0]
            else:
                turn = turn * S
            banks[group] += 13 * turn

    trace = np.eye(3, dtype=object).ravel()
    pay *= np.kron(trace, np.kron(trace, trace))
    return iv, 1200 * unit - diag[0], diag[1], diag[2], banks, pay


def solve(factors, z, ticks=False):
    iv, base, wait, ready, banks, pay = factors
    diagonal = 100 * base - (100 if ticks else z) * wait - z * ready
    blocks = [-100 * banks[0], -z * banks[1], -z * banks[2]]
    rhs = 100 * (np.moveaxis(pay, 0, -1) if z == 100 else pay.sum(axis=0)[:, :, None])
    # Pair order is (4,6), (0,4), (0,6). Each acts trivially on the remaining hand.
    eye = np.eye(9)
    f, g, h = [floats(block, DEN) for block in blocks]
    matrix = np.diag(floats(diagonal, DEN))
    matrix += np.kron(eye, f) + np.kron(g, eye)
    matrix += (
        np.kron(h, eye)
        .reshape((9,) * 6)
        .transpose(0, 2, 1, 3, 5, 4)
        .reshape((729, 729))
    )

    def residual(v):
        y = product(diagonal[:, :, None], v, np.multiply)
        for block, axis in zip(blocks, (1, 3, 2), strict=True):
            ordered = np.moveaxis(v.reshape(2, 9, 9, 9, -1), axis, 3)
            out = product(block, ordered.reshape(2, 81, -1), np.matmul)
            y += np.moveaxis(out.reshape(ordered.shape), 3, axis).reshape(v.shape)
        return rhs * S - y

    def quant(v):
        return np.stack(
            [np.vectorize(int, otypes=[object])(part * S) for part in (v.real, v.imag)]
        )

    ans = quant(np.linalg.solve(matrix, floats(rhs, DEN)))
    ans += quant(np.linalg.solve(matrix, floats(residual(ans), DEN * S)))
    assert np.max(abs(ans)) < 2 * S
    final = residual(ans)
    assert all(type(x) is int for x in final.ravel())
    err = np.max(abs(final))
    assert err * 10**22 < DEN * S, err / (DEN * S)
    assert 54 * (2e-22 + (729 * 3 + 1) * 50000 / S) < 1e-19
    width = iv.mpf([-1, 1]) * iv.mpf("1e-19")
    rows = []
    for j in range(ans.shape[-1]):
        # All three triplets are flattened as row-major operators.
        x, y = ans[:, ::81, j].reshape(2, 3, 3)[:, 1:, 1:]
        row = [
            (iv.mpf(int(x[0, 0] + x[1, 1])) / (2 * S)),
            iv.mpf(int(x[0, 1] + x[1, 0])) / S,
            iv.mpf(int(y[1, 0] - y[0, 1])) / S,
            iv.mpf(int(x[0, 0] - x[1, 1])) / S,
        ]
        rows.append([v + width for v in row])
    return np.array(rows)


def tables(sim, phases=True):
    factors = assemble(sim, phases)
    payments = solve(factors, 100)

    def clock(ticks):
        return np.vstack(
            [solve(factors, z, ticks) for z in (DISCOUNTS if phases else DISCOUNTS[:2])]
        )

    return factors[0], payments, clock(False), clock(True)


def midpoint(v):
    return np.vectorize(lambda z: float(z.mid), otypes=[float])(v)


def adjugate(x):
    def cross(a, b):
        return [a[j - 2] * b[j - 1] - a[j - 1] * b[j - 2] for j in range(3)]

    return np.array([cross(x[i - 2], x[i - 1]) for i in range(3)]).T


def clock(iv, tick, data, payments, axis):
    matrix = data[:, 1:]
    adj = adjugate(matrix)
    det = matrix[0] @ adj[:, 0]
    limits = ("2.1362e-22", "2.1363e-22") if tick else ("-8.0373e-14", "-8.0372e-14")
    assert iv.mpf(limits[0]) < det < iv.mpf(limits[1]), det
    gains = (payments[:, 1:] @ adj) / det
    held = data[:, 0] + matrix @ axis / 2
    predicted = payments[:, 0] + gains @ (held - data[:, 0])
    check = payments[:, 0] + payments[:, 1:] @ axis / 2
    for x, y in zip(predicted, check, strict=True):
        assert abs(x - y) < iv.mpf("1e-10"), x - y
    offset = payments[:, 0] - gains @ data[:, 0]
    first = offset + gains.sum(axis=1)
    if tick:
        # This particular inversion is only a signed score on the tick clock.
        assert first[1] < 0
    else:
        # Every possible question count gives a genuine probability vector.
        z = np.array([iv.mpf(n) / 100 for n in DISCOUNTS])
        powers = np.array([iv.mpf(1)] * 3)

        def interior(y):
            assert all(iv.mpf("0.15") < v < iv.mpf("0.48") for v in y)

        for _ in range(500):
            interior(offset + gains @ powers)
            powers *= z
        interior(offset + (abs(gains) @ powers) * iv.mpf([-1, 1]))
        # An independent test on the joint record rejects this marginal simulator.
        g, m = iv.exp(-iv.mpf(3) / 16), iv.exp(-iv.mpf(2) / 16)
        d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3) / 16)
        assert m / (m + g + d) < iv.mpf("0.33") < iv.mpf("0.47") < first[1]
    return dict(
        table=midpoint(data).tolist(),
        determinant_bounds=list(map(float, limits)),
        gains=midpoint(gains).tolist(),
        offset=midpoint(offset).tolist(),
        at_one=midpoint(first).tolist(),
        probability_bounds=None if tick else [0.15, 0.48],
        held_moments=midpoint(held).tolist(),
        predicted=midpoint(predicted).tolist(),
    )


def reflection(sim, c, s):
    """Check the reduced graph symmetry and the antiunitary on the three retained hands."""
    swap = {0: 0, 4: 6, 6: 4}
    ports = {0: 5, 1: 1, 5: 0}

    def mask(sites):
        return tuple(h for h in ACTIVE if h in sites)

    def image(sites):
        return tuple(sorted(swap[h] for h in sites))

    faces = [mask(f) for f in sim.face_homes]
    assert sorted(faces) == sorted(image(f) for f in faces)
    edges = [
        (mask(f), p)
        for f, p in zip(sim.mesh.pair, sim.mesh.port, strict=True)
        if mask(f)
    ]
    assert sorted(edges) == sorted((image(f), ports[p]) for f, p in edges)
    unitary = np.array([[1, 0, 0], [0, -c, -s], [0, -s, c]])
    for p, mirror in ports.items():
        source = law.pulse(p, np.pi / 6)[:3, :3]
        target = law.pulse(mirror, -np.pi / 6)[:3, :3]
        np.testing.assert_allclose(
            unitary @ source.conj() @ unitary.T, target, atol=1e-12, rtol=0
        )


def control(sim):
    iv, pay, q, k = tables(sim, False)
    c = (1 + iv.sqrt(5)) / 4
    s = iv.sqrt(1 - c * c)
    reflection(sim, float(c.mid), float(s.mid))
    axis = np.array([c, iv.mpf(0), -s])
    odds = (pay[2, 1:] - pay[1, 1:]) @ axis
    assert iv.mpf("4.4226e-6") < odds < iv.mpf("4.4227e-6")
    for table in q, k:
        m = table[:, 1:]
        assert all(abs(z) < iv.mpf("1e-17") for z in m @ axis)
        assert abs(m[0, 0] * m[1, 1] - m[1, 0] * m[0, 1]) > iv.mpf("1e-18")
    return dict(
        axis=midpoint(axis).tolist(), rank=2, direction_bounds=[4.4226e-6, 4.4227e-6]
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (law.BETA, law.MINIMUM2) == (1 / 16, 6)
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    sim = paid_launch.opening()
    assert tuple(paid_launch.ACTIVE) == ACTIVE
    assert np.array_equal(sim.reserve2, [7] + [6] * 19)
    assert np.all(sim.load == 1) and not np.any(sim.electric)
    iv, pay, q, k = tables(sim)
    assert pay[2, 1] > iv.mpf("1.91e-6")  # X launch, first payee 6
    ref = paid_launch.responses(sim)
    d = np.exp((law.GAMMA - 3) / 16)
    np.testing.assert_allclose(ref[2], d * ref[1] / 82.5, atol=1e-12, rtol=0)
    expected = np.stack([ref[2], ref[3:5].sum(axis=0), ref[5:7].sum(axis=0)])
    np.testing.assert_allclose(midpoint(pay), expected, rtol=0, atol=1e-12)
    axis = np.array([iv.mpf(v) / iv.sqrt(14) for v in (2, -1, 3)])
    return dict(
        discounts=[z / 100 for z in DISCOUNTS],
        questions=clock(iv, False, q, pay, axis),
        ticks=clock(iv, True, k, pay, axis),
        payments=midpoint(pay).tolist(),
        phase_control=control(sim),
    )


def verify():
    data = collect()
    saved = json.loads(RECEIPT.read_text())
    if not same(data, saved):
        raise ValueError("Payment clock reconstruction changed")
    for key in ("questions", "ticks"):
        assert data[key]["determinant_bounds"] == saved[key]["determinant_bounds"]
    assert (
        data["phase_control"]["direction_bounds"]
        == saved["phase_control"]["direction_bounds"]
    )
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
