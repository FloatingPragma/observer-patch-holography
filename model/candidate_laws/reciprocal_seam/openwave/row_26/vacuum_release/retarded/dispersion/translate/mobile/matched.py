"""Match two local work measurements before applying the arriving disk pulse."""

import numpy as np

from . import held, joint as j, motion as m, radiation as a

CONTROL = ((-1, 2, 1, -2, 0), (1, -2, 0, 2, -1), (2, 1, 0, -1, -2))


def sequence(order):
    """Both orders in the inversion pair."""
    seq = [
        i for t in order for i in reversed(range(16)) if m.paths.key(m.START[i])[0] == t
    ]
    return seq, [m.mirror(i) for i in reversed(seq)]


def detours():
    """Forward step x side, each listing six sites on the five-edge detour."""
    result = []
    for faces, (x, y, z) in zip(
        a.incidence().reshape(16, 2, 2, 2), m.ROUTES, strict=True
    ):
        for f, start, end in zip(faces, (x, y), (y, z), strict=True):
            ring_paths = []
            for centre in f:
                ring = [tuple(p) for p in 3 * centre + m.MESH.V]
                i = ring.index(start)
                direction = 1 if ring[i - 1] == end else -1
                path = [ring[(i + direction * k) % 6] for k in range(6)]
                assert path[-1] == end
                ring_paths.append(path)
            result.append(ring_paths)
    return result


def field_panel(period):
    # Rows of J are signed changes of outward electric flux per completed detour.
    routes = detours()
    traversals = [[list(zip(line, line[1:])) for line in pair] for pair in routes]
    edges = sorted(
        {tuple(sorted(edge)) for pair in traversals for line in pair for edge in line}
    )
    labels = {e: i for i, e in enumerate(edges)}
    J = np.zeros((32, 2, len(edges)), int)
    for k, pair in enumerate(traversals):
        for side, line in enumerate(pair):
            for x, y in line:
                J[k, side, labels[tuple(sorted((x, y)))]] = -j.Q[k] if x < y else j.Q[k]
    # The opening shield has zero projection on both constant sublattice modes.
    assert m.CHARGE.sum() == m.CHARGE @ (2 * (np.array(m.START)[:, 0] % 3) - 3) == 0
    E = m.MESH.grid(period)[0]

    def phi(x):
        return sum(
            q * m.MESH.potential(E, np.asarray(y), np.asarray(x))
            for q, y in zip(m.CHARGE, m.START, strict=True)
        )

    E0 = np.array([phi(x) - phi(y) for x, y in edges])
    return edges, J, E0


def field_work(seq, J, E0, weight, visibility):
    # One side choice for the entire path. The initial placement costs zero extra.
    idx = (2 * np.array(seq)[:, None] + np.arange(2)).ravel()
    current = J[idx].cumsum(axis=0)
    increase = (np.sum(current**2, axis=2) + 2 * (current @ E0)) / 108
    probability = np.full(32, weight)
    probability[::2] /= visibility[seq] ** 2
    assert abs(weight + probability.sum() - 1) < 1e-14
    return probability @ increase


def prepare():
    orders, d, prices = m.paths_and_costs()
    visibility = j.light.V ** (m.CHARGE**2)
    w = 1 / (17 + np.sum(visibility**-2))
    opening = np.array(
        [
            [w * (17 * even + odd @ (visibility**-2) - 32) for even, odd in pair]
            for pair in prices
        ]
    ).mean(axis=1)
    _, J, E0 = field_panel(j.light.PERIOD)
    field = np.array(
        [
            [field_work(seq, J, E0, w, visibility) for seq in sequence(order)]
            for order in orders
        ]
    ).mean(axis=(1, 2))
    pair = d.mean(axis=1)
    axis = m.MESH.U[1] @ m.MESH.B
    radial = (a.incidence() @ m.MESH.B) @ axis
    moments = -pair @ (j.Q**2 * radial.mean(axis=1))
    # Recompute probabilities by solving the three matching constraints.
    basis = np.array([orders.index(t) for t in CONTROL])
    costs = np.array([np.ones(len(orders)), opening, field])
    mix = np.linalg.solve(costs[:, basis], costs.mean(axis=1))
    assert min(mix) > 0
    # The three supports were found by maximizing the geometric moment.
    # Recheck the linear-program upper bound on all 120 rows.
    dual = np.linalg.solve(costs[:, basis].T, moments[basis])
    slack = dual @ costs - moments
    assert min(slack) > -2e-12
    uniform = np.ones(len(orders)) / len(orders)
    matched = np.zeros_like(uniform)
    matched[basis] = mix
    np.testing.assert_allclose(costs @ matched, costs @ uniform, rtol=0, atol=2e-14)
    old = j.prep()[1]
    short = field[[orders.index(t) for t in j.CONTROL]]
    f = old["first_fraction"]
    choices = np.vstack([uniform, matched])
    return choices @ pair, dict(
        orders=[list(t) for t in CONTROL],
        fractions=mix.tolist(),
        mobility=w / 32,
        dual=dual.tolist(),
        minimum_slack=slack.min(),
        opening_orders=opening[basis].tolist(),
        field_orders=field[basis].tolist(),
        moment_orders=moments[basis].tolist(),
        opening=(choices @ opening).tolist(),
        field=(choices @ field).tolist(),
        previous_field=short @ [f, 1 - f],
        moments=(choices @ moments).tolist(),
    )


def run():
    pair, cal = prepare()

    def read(s, r, age, exposure):
        responses = cal["mobility"] * exposure @ pair.T
        return dict(
            width=s,
            radius=r,
            ages=age,
            summed=responses.sum(axis=0).tolist(),
            per_trial=responses.mean(axis=0).tolist(),
            fixed_min=responses.min(axis=0).tolist(),
            fixed_max=responses.max(axis=0).tolist(),
        )

    trials = []
    radii = [96, 120, 128, 160]
    targets = (
        a.incidence()[None, :, :, :]
        + np.array(radii)[:, None, None, None] * m.MESH.U[1]
    )
    for s in (9, 15):
        z = a.disk(s)
        lap = 6 * z - sum(np.roll(z, tuple(d), axis=(0, 1)) for d in m.MESH.U)
        flux = a.history(-a.H * lap, 512, targets)
        for k, r in enumerate(radii):
            age = 385 if k < 2 else 513
            values = j.invert(flux[:age, k] * j.Q[None, :, None]).mean(axis=-1)
            trials.append(read(s, r, age, values))
    extra = read(12, 112, 449, held.arrival(12, 112))
    return dict(calibration=cal, trials=trials, post_hoc=extra)


if __name__ == "__main__":
    m.save(run(), "matched.json")
