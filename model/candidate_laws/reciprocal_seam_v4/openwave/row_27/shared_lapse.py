"""Two references and a withheld return from a single terminal placement stream."""

import json
from math import asin, exp
from pathlib import Path

import numpy as np

from ..row_04 import rail_tag as rt
from . import rail_match as rm

OUT = Path(__file__).with_suffix(".json")
N, SHOTS, SEED = 1024, 2**27, 6201907
G, J = (rt.NAMES.index(c) for c in "GJ")
AB, AC, BC = (4, 5), (4, 8), (5, 8)  # zero-based signed principal phase order
KEYS = [(4, i) for i in range(11) if i != 4] + [BC]


def release(circulation=False):
    s, order = rt.guide(1)
    if circulation:
        ids, rail = rt.inputs()
        rows = {k: row[:3] for k, *row in rail["local_rows"]}
        face = rm.indices(json.loads(rm.FACES.read_text()))

        def dart(a, b):
            return int(face[a, rows[a].index(b)] == 5)

        flux = [dart(a, b) - dart(b, a) for a, b in s.edges]
        s = rt.Sector(s.edges, dict(zip(s.owners, s.initial, strict=True)), flux)
        assert [
            (rt.NAMES[ids.index(a)] + rt.NAMES[ids.index(b)], x)
            for (a, b), x in zip(s.edges, flux, strict=True)
            if x
        ] == [("AJ", 1), ("GA", 1)]
    return s, order


def step(circulation=False):
    s, order = release(circulation)
    return np.column_stack([s.evolve(5, np.eye(11)[j])[order] for j in order])


def waiting(z):
    """Distribution of whole-return delays that erases all off-diagonal lines."""
    out = np.ones(1)
    for i, j in zip(*np.triu_indices(len(z), 1), strict=True):
        angle = abs(np.angle(z[j] / z[i]))
        m = int(np.ceil(np.pi / (2 * angle)))
        q = np.zeros(2 * m + 1)
        q[[0, m, 2 * m]] = [1, -2 * np.cos(m * angle), 1]
        out = np.convolve(out, q / q.sum())
    return out


def filters(u):
    phases = np.sort(np.angle(np.linalg.eigvals(u)))
    z = np.exp(1j * phases)
    pairs = [(i, j) for i in range(11) for j in range(11) if i != j] + [(0, 0)]
    roots = np.array([z[j] / z[i] for i, j in pairs])
    v = roots[None, :] ** np.arange(N)[:, None]
    f = np.linalg.pinv(v)[[pairs.index(key) for key in KEYS]]
    assert (
        np.max(abs(f @ v - np.eye(len(pairs))[[pairs.index(k) for k in KEYS]])) < 1e-11
    )
    return z, f


def terminals(u, start, launch=G):
    """Every row is one fresh cohort. Read the two mutually exclusive indicators."""
    x = np.linalg.matrix_power(u, start)[:, launch]
    rows = []
    for _ in range(N):
        rows.append(abs(x[[G, J]]) ** 2)
        x = u @ x
    return np.array(rows)


def sample(rows, rng):
    p, q = np.round(rows.T, 9)
    first = rng.binomial(SHOTS, p)
    second = rng.binomial(SHOTS - first, q / (1 - p))
    return np.column_stack((first, second)) / SHOTS


def error(f):
    return 0.00036 * np.linalg.norm(f, axis=1) + 1e-9 * np.linalg.norm(f, ord=1, axis=1)


def self_gap(f, rates):
    """J calibrates separately with a fresh launch at J."""
    b = f[[KEYS.index(AC), KEYS.index(BC)]]
    x, y = abs(b @ rates)
    a, d = error(b)
    return np.log([(x - a) / (y + d), (x + a) / (y - d)])


def infer(z, f, origin, later, *, sampled=True):
    """No eigenvector, J preparation or stop label enters the inference."""
    early, late = f @ origin, f @ later
    err = error(f)
    if not sampled:
        err = np.zeros_like(err)

    def interval(k):
        angles = np.angle(late[k] / early[k])
        phase_rad = [
            asin(err[k] / abs(e)) + asin(err[k] / abs(last))
            for e, last in zip(early[k], late[k], strict=True)
        ]
        phase = np.column_stack((angles - phase_rad, angles + phase_rad))
        assert 0 < np.min(phase) <= np.max(phase) < np.pi
        return phase

    a = KEYS.index(AB)
    phase = interval(a)
    lo, hi = abs(early) - err[:, None], abs(early) + err[:, None]
    assert np.min(lo) > 0
    i, j = KEYS.index(AC), KEYS.index(BC)
    gap_g = np.log([lo[i, 0] / hi[j, 0], hi[i, 0] / lo[j, 0]])
    products = np.column_stack((lo[:, 1] ** 2 / hi[:, 0], hi[:, 1] ** 2 / lo[:, 0]))
    gap_j = np.log(products[i] / products[j, ::-1])
    assert min(*gap_g, *gap_j) > 0
    ratio = gap_g / gap_j[::-1]
    alt_g = np.log([lo[a, 0] / hi[j, 0], hi[a, 0] / lo[j, 0]])
    alt_j = np.log(products[a] / products[j, ::-1])
    assert min(*alt_g, *alt_j) > 0
    t_g, t_j = phase[0] / gap_g[::-1], phase[1] / gap_j[::-1]
    # All J weights, up to a common factor, using only the G launch.
    scaled = {k: products[i] for i, (_, k) in enumerate(KEYS[:-1])}
    scaled[4] = products[a] * products[i] / products[j, ::-1]
    weights = np.array([scaled[k] for k in range(11)])
    total = np.sum(weights, axis=0)
    m = abs(weights.mean(axis=1) @ (z**3))
    radius = (total[1] - total[0]) / 2
    hit = (np.maximum([m - radius, m + radius], 0) / total[::-1]) ** 2
    return dict(
        log_gaps_G_J=[gap_g.tolist(), gap_j.tolist()],
        phase_G_J=phase.tolist(),
        ratio_J_over_G=ratio.tolist(),
        second_line_J_over_G=(alt_g / alt_j[::-1]).tolist(),
        second_phase_G_J=interval(i).tolist(),
        G_elapsed=t_g.tolist(),
        J_predicted=(t_g * ratio).tolist(),
        J_from_shared_reference=t_j.tolist(),
        J_self_at_three=hit.tolist(),
    )


def report():
    u = step()
    z, f = filters(u)
    early, late = (terminals(u, n) for n in (4, 7))
    rng = np.random.default_rng(SEED)
    held = json.loads(rt.OUT.read_text())
    hits = [r[4] for r in held["sample"]["rows"] if r[0] == "J" and r[2] == "1"]
    shared = infer(z, f, sample(early, rng), sample(late, rng))
    check = self_gap(f, sample(terminals(u, 4, J), rng)[:, 1])
    elapsed = np.array(shared["phase_G_J"][1]) / check[::-1]
    drive = step(True)
    other = infer(z, f, *(sample(terminals(drive, n), rng) for n in (4, 7)))
    factors = {
        key: (np.array(other[key]) / shared[key][::-1]).tolist()
        for key in ("ratio_J_over_G", "second_line_J_over_G")
    }
    return dict(
        inputs=rt.PINS,
        trial_digest=rt.TAGS,
        seed=SEED,
        shots_per_lag=SHOTS,
        lags=N,
        maximum_preparation_delay=len(waiting(z)) - 1,
        unblinded_starts=[4, 7],
        frequency=float(np.angle(z[5] / z[4])),
        simultaneous_failure=4 * 54 * exp(-SHOTS * 0.00036**2),
        inferred=shared,
        held_J_gap=check.tolist(),
        held_J_elapsed=elapsed.tolist(),
        face_5=other,
        changes=factors,
        nominal=infer(z, f, early, late, sampled=False),
        J_free_marked_hits=hits,
        J_attempts=held["sample"]["shots"],
        J_error=held["simultaneous_error"],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
