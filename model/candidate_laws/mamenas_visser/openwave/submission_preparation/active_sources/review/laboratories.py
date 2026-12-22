"""Recompute raw recoil and entropy statistics without using the producers' estimators."""

import gzip
import json
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from scipy.special import softmax, logsumexp
from scipy.optimize import root


def load(path):
    b = Path(path).read_bytes()
    return json.loads(gzip.decompress(b) if Path(path).suffix == ".gz" else b)


def h(p):
    v = np.array(p, float)
    v = v[v > 0]
    v /= sum(v)
    return float(-np.sum(v * np.log(v)))


def recoil(rootdir):
    cfg = load(rootdir / "instrument.json")

    def axis(i, j):
        x, y = np.array(cfg["ports"])[[i % 12, j % 12]]
        return -cfg["theta"] * (np.sqrt(2) * (x + y) + np.cross(x, y)) / 4

    ref = axis(0, 5)
    e = np.eye(3)
    _, B = np.linalg.eigh(1j * np.cross(ref / np.linalg.norm(ref), e).T)
    poses = list(zip(cfg["route"][1:], cfg["route"][2:]))
    transitions = {}
    for active in (0.5, 15 / 32):
        M = np.eye(9)
        for i, j in poses + poses[::-1]:
            R = Rotation.from_rotvec(axis(i, j)).as_matrix()
            Q = ((1 - active) * np.eye(9) + active * np.kron(R, R)) / 2
            T = np.linalg.solve(
                np.eye(9) - Q, Q @ (np.eye(9) - np.linalg.matrix_power(Q, 32))
            ) / (1.0 - 2**-32)
            M = T @ M
        transitions[active] = np.column_stack(
            [
                np.diag(
                    B.conj().T @ (M @ np.outer(v, v.conj()).ravel()).reshape(3, 3) @ B
                ).real
                for v in B.T
            ]
        )
    support = ((0, 1), (0, 2), (1, 1), (1, 2))
    dd = np.array([1, -1, -1, 1]) / 12
    came = np.zeros((3, 3))
    for (i, j), d in zip(support, dd):
        T = transitions[0.5 if i == j else 15 / 32]
        came[i] += d * T[:, j] / 2
        came[j] += d * T[:, i] / 2
    diff = e.shape[0]
    d = np.arange(diff)[:, None] - np.arange(diff)[None, :]
    survived = (1 - 2**-32) ** len(poses * 2)
    predicted = (
        np.array(
            [
                np.sum(came * (d != 0)) / 2,
                np.sum(came * abs(d)) / 2,
                np.sum(came * d * d),
            ]
        )
        * survived
    ).tolist()
    assert np.allclose(
        predicted, [0.0000966965, 0.000173260813, 0.000652778910], atol=6e-11
    )
    out = {}
    for lab in load(rootdir / "records.json"):
        sample = {}
        for name, arms in lab["banks"].items():
            m = -1 if name == "reversed" else 0 if name == "uncoupled" else 1
            stats = []
            for arm in ("low", "high"):
                v = arms[arm]
                sums = []
                for k, to in [
                    ("impulse", "timeout"),
                    ("independent_clock", "independent_clock_timeout"),
                ]:
                    x = np.array(v[k])
                    cols = x.T
                    a, b, c, d, k1, k2 = cols[[1, 2, 4, 5, 6, 7]]
                    n = cols[-1]
                    assert sum(n) + sum(v[to]) == v["n"] and np.all(a + b == c + d)
                    assert np.all((a == c) & (b == d) | (a == d) & (b == c))
                    p = m * (c - a)
                    if k == "impulse":
                        assert (k1 == p).all() and (k2 == -p).all()
                        sums.extend(
                            [sum(n * (a != c)), sum(n * np.abs(k1)), sum(n * k1)]
                        )
                    else:
                        assert np.all(k1 == p**2) and np.all(k2 == k1)
                        sums.append(sum(n * (k1 + k2)))
                stats.append(np.array(sums) / v["n"])
            sample[name] = (stats[1] - stats[0]).tolist()
        out[str(lab["seed"])] = sample
    held = out["19764137"]["return"]
    assert held[0] > 0 and held[1] > 0 and held[3] > 0 and abs(held[2]) < 1e-5
    # In both completions the high source has positive total energy 2, low energy 3.
    return dict(
        predicted_incidence_absolute_kinetic=predicted,
        measured_incidence_absolute_signed_work=out,
        active_source_same_recoils_if_pressure_zero_or_2_over_3=[-1, 1],
        common_work_energy_budget_unmeasured=True,
    )


def mesh(length):
    u, v, m = length
    r = m / (2 * np.sin(np.pi / 5))
    dz = np.sqrt(m * m - (2 * r * np.sin(np.pi / 10)) ** 2)
    a = np.arange(10) * np.pi / 5
    verts = np.column_stack(
        [r * np.cos(a), r * np.sin(a), (-1) ** np.arange(10) * dz / 2]
    )
    ends = [
        [0.0, 0.0, dz / 2 + np.sqrt(u * u - r * r)],
        [0.0, 0.0, -dz / 2 - np.sqrt(v * v - r * r)],
    ]
    hull = ConvexHull(np.vstack([verts, ends]))
    return float(hull.area), float(hull.volume)


def measured_mesh(e, groups, target):
    out = []
    for group in range(3):
        each = [d for k, d in zip(groups, e) if k == group]
        same = sum(sum(np.array(d["pair"])[[0, 3]]) for d in each) / sum(
            sum(d["pair"]) for d in each
        )
        times = np.sum([d["ticks"] for d in each], axis=0)
        active = np.sum(
            [np.asarray(d["signs"])[:, [1, 3, 5]].sum(axis=1) for d in each], axis=0
        )
        out.append((times / active) @ np.array([1 - same, same]))
    a, v = mesh(out)
    return a, v, a * (target / v) ** (2 / 3)


def ball(rootdir):
    material = load(rootdir / "material.json.gz")
    eq = load(rootdir / "equilibrium.json.gz")
    edges = material["edges"]
    vis = material["visible"]
    assert set(range(12)) - set(vis) == {4}

    def grouping(e):
        return 0 if 0 in e else 1 if 3 in e else 2

    groups = list(map(grouping, edges))
    eg = list(map(grouping, eq["constrained_edges"]))
    spins = 1 - 2 * ((np.arange(2048)[:, None] >> np.arange(11)) & 1)
    observ = np.column_stack(
        [
            spins[:, vis.index(i)] * spins[:, vis.index(j)]
            for i, j in eq["constrained_edges"]
        ]
    )

    # Solve the dual moment equations independently, starting at zero multipliers.
    def solve(setting=None, measured=None):
        mu = (
            (np.array(setting[:3]) / np.array([5, 5, 20]))[eg]
            if measured is None
            else measured
        )

        def moments(t):
            w = softmax(observ @ t)
            return w @ observ - mu

        def cov(t):
            w = softmax(observ @ t)
            m = w @ observ
            return (observ.T * w) @ observ - np.outer(m, m)

        opt = root(moments, np.zeros(len(mu)), jac=cov)
        assert opt.success and np.max(abs(moments(opt.x))) < 1e-9
        return softmax(observ @ opt.x), opt.x

    edge_positions = [edges.index(a) for a in eq["constrained_edges"]]

    def raw_pair_means(edges_read):
        pairs = np.array([edges_read[i]["pair"] for i in edge_positions])
        return (pairs @ np.array([1, -1, -1, 1])) / pairs.sum(axis=1)

    ordinary = eq["panels"][0]["variants"][0]
    _, equilibrium_score = solve(measured=raw_pair_means(ordinary["edges"]))
    log_norm = logsumexp(observ @ equilibrium_score)
    empir = -np.log(np.array(ordinary["joint_sector"]) / sum(ordinary["joint_sector"]))
    reported = {}
    target = eq["panels"][0]["mesh"][1]
    panels = {}
    base = {}
    maxerr = 0.0
    min_cond = 1.0
    for panel in material["panels"]:
        name, t = panel["arm"], panel["t"]
        n = panel["joint_sector"]
        A, V, fixed = measured_mesh(panel["edges"], groups, target)
        base[name, t] = (h(n), fixed)
        assert max(abs(x - y) for x, y in zip((A, V), panel["mesh"])) < 2e-6
    for panel in eq["panels"]:
        name, t = panel["arm"], panel["t"]
        p, theta = solve(panel["setting"])
        maxerr = max(maxerr, float(np.max(abs(theta - panel["multipliers"]))))
        m = (np.array(panel["setting"][:3]) / np.array([5, 5, 20]))[
            [grouping([4, k]) for k in eq["neighbors"]]
        ]
        nidx = [vis.index(i) for i in eq["neighbors"]]
        unit = np.prod(spins, axis=1)
        for v in panel["variants"]:
            d = v["phase"]
            w = p + d * unit / 2048
            nb = spins[:, nidx]
            gain = np.linalg.solve((nb.T * w) @ nb, m)
            cond = (1 + nb @ gain) / 2
            min_cond = min(min_cond, cond.min(), 1 - cond.max())
            assert min_cond > 0
            assert abs(h(w) - h(p) + v["relative_entropy"]) < 1e-11
            if v["joint_sector"] is not None:
                A, V, F = measured_mesh(v["edges"], groups, target)
                assert abs(V - target) < 2e-6
                native_local = float(
                    log_norm - equilibrium_score @ raw_pair_means(v["edges"])
                )
                native_joint = float(
                    empir @ np.array(v["joint_sector"]) / sum(v["joint_sector"])
                )
                reported[name, t, d] = (native_local, native_joint)
                panels[name, t, d] = (h(v["joint_sector"]), F)
    ref = eq["panels"][0]
    assert maxerr < 1e-8

    def held(data, is_eq):
        res = {}
        for dx in [1 / 32, 1 / 64]:

            def get(s, t):
                return data[(s, t, 0) if is_eq else (s, t)]

            sp, ap = np.subtract(get("pole", dx), get("pole", -dx))
            sb, ab = np.subtract(get("belt", dx), get("belt", -dx))
            eta = -sp / ap
            r = (sb + eta * ab) / (2 * dx)
            res[str(dx)] = dict(pole_price=eta, held_belt_residual=r)
        return res

    blind = base["hidden", 1 / 32][0] - base["hidden", -1 / 32][0]
    parity = base["parity", 1 / 32][0] - base["parity", -1 / 32][0]
    plus = panels["ordinary", 0, 0][0] - panels["ordinary", 0, 1 / 32][0]
    minus = panels["ordinary", 0, 0][0] - panels["ordinary", 0, -1 / 32][0]
    assert plus > 0.00048 and minus > 0.00048
    ranges = load(rootdir / "ranging.json.gz")
    timing = {
        "-".join(map(str, row["route"])): float(
            np.average(np.arange(len(row["ticks"])), weights=row["ticks"])
        )
        for row in ranges["routes"]
    }
    ordinary_setting = np.array(ref["setting"][:3])
    base_lengths = 45 / 32 + ordinary_setting * np.array([9 / 160, 9 / 160, 9 / 640])

    # Surface slopes of a convex hull at constant volume evaluated through
    # its geometric gradient, separate from either held strain's measured price.
    def vary(k, step):
        dl = np.eye(3)[k] * [9 / 160, 9 / 160, 9 / 640] * step
        return (
            np.array(mesh(base_lengths + dl)) - np.array(mesh(base_lengths - dl))
        ) / (2 * step)

    gr = np.array([vary(k, 0.00003) for k in range(3)])
    resp = []
    for k in (0, 2):
        coeff = -gr[k, 1] / gr[1, 1]
        area_slope = gr[k, 0] + coeff * gr[1, 0]
        direction = np.eye(3)[k] + np.eye(3)[1] * coeff
        entropy_slope = (
            -np.array(ref["multipliers"]) @ (direction / np.array([5, 5, 20]))[eg]
        )
        resp.append((entropy_slope, area_slope))
    (s1, a1), (s2, a2) = resp
    floor = abs(s1 * a2 - s2 * a1) / (abs(a1) + abs(a2))
    assert 0.00047384 < floor < 0.0004739
    held_scans = {}
    for strain in ["pole", "belt"]:
        for dx in [1 / 32, 1 / 64]:
            held_scans[f"{strain}:{dx}"] = (
                (np.array(reported[strain, dx, 0]) - reported[strain, -dx, 0])
                / (2 * dx)
            ).tolist()
    assert max(abs(x - y) for x, y in reported.values()) < 0.00003
    return dict(
        separately_measured_local_and_joint_modular_slopes=held_scans,
        maximum_observed_whole_versus_local_score=max(
            abs(x - y) for x, y in reported.values()
        ),
        independent_minimax_residual=floor,
        stationary_strain_slopes=resp,
        held_registered=held(base, False),
        held_maxent=held(panels, True),
        ordinary_exposed_entropy=panels["ordinary", 0, 0][0],
        stationary_area_volume=ref["mesh"],
        independent_dual_maximum_coordinate_difference=maxerr,
        minimum_hidden_conditional=min_cond,
        ordinary_minus_parity_controls=[plus, minus],
        parity_versus_hidden=[parity, blind],
        flight_mean_ticks=timing,
    )
