"""Four matched letter reports across two independent turns of one visit."""

from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
from flint import acb, arb, ctx
import numpy as np

from . import survey_kernel as s, one_visit, ruler_area

OUT = Path(__file__).with_suffix(".json")
EDGES = list(combinations(range(1, 5), 2))
UNIT = 10**12
FACES = list(combinations(range(1, 5), 3))
EYE = np.eye(81)
ODD = np.array(
    [
        (EYE - EYE.reshape((3,) * 8).swapaxes(i - 1, j - 1).reshape(81, 81)) / 2
        for i, j in EDGES
    ]
)
L, R = [EYE - (1 + 1j) * e for e in [ODD[0], ODD[-1]]]


@lru_cache(maxsize=1)
def reference():
    """After 12, before 34. Equivalently undo only 34 on the B reference."""
    with ctx.workprec(1024):
        cert = s.rl.rs.ref
        weights, _ = s.reference()
        base = [weights[-1] / 3 for _ in EDGES]
        for (word, root), weight in zip(s.rl.MODES, weights[:3], strict=True):
            stock = tuple(map(int, word))
            eye, h, _ = cert.support(stock)
            _, odd, _ = cert.signs(stock)
            if root == 200000:
                h, root = h - eye, 100000
            t = eye - acb(1, 1) * odd(3, 4)
            obs = [t * odd(i, j) * cert.dag(t) for i, j in EDGES]
            (rates,) = cert.traces(eye, h, obs, (root,), rounds=630)
            base = [x + weight * y for x, y in zip(base, rates, strict=True)]
        assert all(t.rad() < arb("1e-8") for t in base)
        assert all(base[i].overlaps(base[5 - i]) for i in (0, 1))
        return base


def geometry(p):
    """36 volume squared and full surface in the mismatch calibration."""
    lengths = {e: 1 + x for e, x in zip(EDGES, p, strict=True)}
    a, b, c, d, e, f = lengths.values()
    u, v, w = (a + b - d) / 2, (a + c - e) / 2, (b + c - f) / 2
    det = a * b * c + 2 * u * v * w - a * w * w - b * v * v - c * u * u
    area = 0
    for tri in FACES:
        x, y, z = [lengths[edge] for edge in combinations(tri, 2)]
        area += ((x + y + z) ** 2 - 2 * (x * x + y * y + z * z)).sqrt() / 4
    return det, area


def varied(base, case, u, v):
    """Hold q2 and q3 increments equal to u on both families."""
    a, c, d = (u - 2 * v, 0, v) if case == "near" else (0, v, u / 2)
    delta = [a, 0, c, d, 0, a]
    return [x + y for x, y in zip(base, delta, strict=True)]


def gradient(base, delta):
    # Exact derivatives of the cubic determinant and quadratic face squares.
    x, y, z, a, b, c = [q + 1 for q in base]

    dx, dy, dz, da, db, dc = delta
    u, v, w = (x + y - a) / 2, (x + z - b) / 2, (y + z - c) / 2
    k, m, n = (dx + dy - da) / 2, (dx + dz - db) / 2, (dy + dz - dc) / 2
    det = dx * (y * z - w * w) + dy * (x * z - v * v) + dz * (x * y - u * u)
    det += 2 * (k * (v * w - z * u) + m * (w * u - y * v) + n * (u * v - x * w))
    area = 0
    for tri in FACES:
        ids = [EDGES.index(pair) for pair in combinations(tri, 2)]
        lengths = [1 + base[i] for i in ids]
        rad = sum(lengths) ** 2 - 2 * sum(f * f for f in lengths)
        area += sum(
            delta[i] * (sum(lengths) - 2 * f) for i, f in zip(ids, lengths, strict=True)
        ) / (4 * rad.sqrt())
    return det, area


def slopes(base):
    def directional(delta):
        return gradient(base, delta)

    pair = directional([1, 0, 0, 0, 0, 1])
    rim = directional([0, 0, 1, 0, 0, 0])
    mid = directional([0, 0, 0, 1, 0, 0])
    assert min(pair[0], rim[0], mid[0]) > 0
    near = -pair[0] / (mid[0] - 2 * pair[0])
    far = -mid[0] / (2 * rim[0])
    return (
        (near, pair[1] + (mid[1] - 2 * pair[1]) * near),
        (far, mid[1] / 2 + rim[1] * far),
    )


def restore(base, case, u):
    """An equal-volume branch, with an enclosure for every reference in the input intervals."""
    zero = [arb(0)] * 6
    interval = arb("-.001").union(arb(".001"))
    all_u = arb("-.0004").union(arb(".0004"))
    both = varied(base, case, all_u, interval)
    sign = -1 if case == "near" else 1
    dv = varied(zero, case, 0, 1)
    assert sign * gradient(both, dv)[0] > arb(".1")
    # Find a nominal root, then certify on both sides including all
    # uncertainties of the survey, avoiding cancellation by Simpson's rule.
    mid = [q.mid() for q in base]
    ref = geometry(mid)[0]
    lo, hi = arb("-.001"), arb(".001")
    for _ in range(55):
        centre = (lo + hi) / 2
        diff = geometry(varied(mid, case, u, centre))[0] - ref
        if sign * diff < 0:
            lo = centre
        else:
            hi = centre

    def check(v, offset=u):
        d = varied(zero, case, offset, v)

        def f(t):
            return gradient([x + y * t for x, y in zip(base, d, strict=True)], d)[0]

        return sign * (f(0) + 4 * f(0.5) + f(1)) / 6

    # u and v are correlated in the near arm. Monotonicity in u lets
    # the corner checks certify existence on the entire branch.
    assert gradient(both, varied(zero, case, 1, 0))[0] > 0
    tip = arb(1) / 2500
    assert check(arb(-1) / 1000, sign * tip) < 0 < check(arb(1) / 1000, -sign * tip)
    err = arb("2e-9")
    assert check(centre - err) < 0 < check(centre + err)
    result = (centre - err).union(centre + err)
    assert interval.contains(result)
    return result


def launch(change):
    # Uniform background on sites 0,5 is unchanged. The interior perturbation
    # can be prepared by replacing some of the uniform stock by a random pair.
    return sum(d * (p - EYE / 3) / 18 for d, p in zip(change, ODD, strict=True))


def letters(rho):
    table = np.zeros(81)
    for frame in one_visit.bases():
        u = np.kron(frame, frame)
        k = np.kron(u, u)
        table += (k.conj().T @ rho @ k).diagonal().real / 4
    return table


def bins(rho):
    e = s.m.e
    slots = [e.triples(L.conj().T @ rho @ L)[0], e.triples(R @ rho @ R.conj().T)[1]]
    return [
        (e.labels(cut).conj().T @ x @ e.labels(cut)).diagonal().real
        for x, cut in zip(slots, "AB", strict=True)
    ]


def pack(x):
    return np.rint(np.asarray(x, dtype=float) * UNIT).astype(np.int64).tolist()


def report():
    s.m.survey()
    rho = L @ s.full_reference("A") @ L.conj().T
    with ctx.workprec(192):
        origin = reference()
        det, area = geometry(origin)

        def sample(p):
            change = np.array([float(x - y) for x, y in zip(p, origin, strict=True)])
            cost = np.where(change > 0, 1.5 * change, -3 * change).sum()
            assert cost < 0.0015
            x = rho + launch(change)
            volume2, surface = geometry(p)
            assert volume2.overlaps(det)
            return dict(
                odd=pack(p),
                letter=pack(letters(x)),
                labels=pack(bins(x)),
                surface=pack(surface),
                replacement=pack(cost),
            )

        cases = {"reference": sample(origin)}
        for case in ("near", "far"):
            for sign in (-1, 1):
                u = arb(sign) / 2500
                v = restore(origin, case, u)
                cases[case + str(sign)] = sample(varied(origin, case, u, v))
        for sign in (-1, 1):
            d = ruler_area.matched(origin, arb(sign) / 5000)
            cases["matched" + str(sign)] = sample(
                [x + y for x, y in zip(origin, d, strict=True)]
            )
        return dict(
            level=4,
            seed=2026120113,
            release="20261203-electric-seams-v1",
            manifest_sha256=s.m.act.MANIFEST,
            holders=s.m.act.HOLDERS,
            scale=UNIT,
            edges=EDGES,
            volume=pack(det.sqrt() / 6),
            area=pack(area),
            derivatives=pack(slopes(origin)),
            cases=cases,
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
