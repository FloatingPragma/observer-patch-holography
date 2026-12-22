"""Offline replay and separate record-to-bound checks of the ten dipole tests."""

from hashlib import sha256
import json
from math import dist, fsum, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import speed

HERE = Path(__file__).parent
SEEDS = ("717002", "818010", "919006", "1020040", "1130007")
Z = NormalDist().inv_cdf(1 - 0.01 / 10)


def test_offline(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("archived certificates must suffice without optimization")

    monkeypatch.setattr(speed, "linprog", forbidden)
    saved = json.loads((HERE / "speed.json").read_bytes())
    assert saved["plan"] == sha256((HERE / "MOTION_PLAN.md").read_bytes()).hexdigest()
    assert saved["moment"] == sha256((HERE / "moment.json").read_bytes()).hexdigest()
    assert saved["cutoff"] == pytest.approx(Z, abs=1e-13)
    assert set(saved["histories"]) == set(SEEDS)
    actual = speed.run()
    for seed in SEEDS:
        old = saved["histories"][seed]
        new = actual["histories"][seed]
        assert new["surface_max"] == pytest.approx(old["surface_max"], rel=1e-12)
        for label in ("all", "pair"):
            assert set(old[label]) == set(new[label])
            for key, v in old[label].items():
                if isinstance(v, (int, str)):
                    assert new[label][key] == v
                else:
                    assert new[label][key] == pytest.approx(v, rel=1e-10, abs=1e-12)


def reached(edges):
    adj = {}
    for i, j in edges:
        adj.setdefault(i, set()).add(j)
    pending = [0]
    seen = {0}
    while pending:
        for j in adj.get(pending.pop(), ()):
            if j not in seen:
                seen.add(j)
                pending.append(j)
    return seen


def check_attainment(file, edges, c, row):
    # Python integers throughout, using complementary slackness edge by edge.
    with np.load(file, allow_pickle=False) as data:
        assert all(data[k].dtype == np.dtype("<i8") for k in data.files)
        g, h = data["g"].tolist(), data["h"].tolist()
        for field, price, sign in (("forward", g, 1), ("reverse", h, -1)):
            flow = data[field].tolist()
            assert len(price) == len(c)
            net = [0] * len(c)
            for (i, j), amount in zip(edges, flow, strict=True):
                assert amount >= 0 and price[j] - price[i] <= 1
                assert amount == 0 or price[j] - price[i] == 1
                net[i] -= amount
                net[j] += amount
            assert net == [sign * a for a in c]
            assert sum(flow) == row[field]
    # Twice the unit-speed positions and offsets. Absolute origins cancel.
    x = [a - b for a, b in zip(g, h, strict=True)]
    t = [-a - b for a, b in zip(g, h, strict=True)]
    assert all(abs(x[j] - x[i]) <= 2 + t[j] - t[i] for i, j in edges)
    optimum = sum(a * xi for a, xi in zip(c, x, strict=True))
    assert optimum == row["forward"] + row["reverse"] > 0
    return optimum


@pytest.mark.parametrize("seed", SEEDS)
def test_records(seed):
    saved = json.loads((HERE / "speed.json").read_bytes())["histories"][seed]
    with np.load(HERE / f"{seed}.npz", allow_pickle=False) as data:
        p, q = data["parent"], data["charge"]
    with np.load(HERE / f"{seed}-moments.npz", allow_pickle=False) as data:
        u, y, cov = data["basis"][:, :3], data["y"][:, :3], data["cov"][:3, :3]
    t, end = np.where(p >= 0)
    edges = sorted(
        {
            (i, j)
            for i, j in zip(p[t, end].tolist(), end.tolist(), strict=True)
            if i != j
        }
    )
    mutual = reached(edges) & reached((j, i) for i, j in edges)
    outside = sorted(set(range(q.shape[1])) - mutual)
    assert not q[-1].any() and len(y) == len(q) - 1
    surface = max(dist(u[i], u[j]) for i, j in edges)
    assert saved["surface_max"] == pytest.approx(surface, rel=1e-12)
    size = np.count_nonzero(q[:-1], axis=1)
    assert (size >= 2).all() and np.all(q.sum(1) == 0)
    for label in ("all", "pair"):
        row = saved[label]
        use = ~q[:-1, outside].any(axis=1)
        if label == "pair":
            use &= size == 2
        slots = np.flatnonzero(use)
        n = len(slots)
        assert n == row["used"]
        obs = q[slots]
        # Select using the design alone, independently via a direct SVD.
        design = np.einsum("ij,jk->ik", obs, u)
        _, s, v = np.linalg.svd(design - design.mean(0), full_matrices=False)
        assert s[0] ** 2 - s[1] ** 2 > 1e-7
        axis = v[0] if max(v[0]) > -min(v[0]) else -v[0]
        assert axis == pytest.approx(row["axis"], abs=1e-11)
        z = [round(float(a) * 1_000_000) for a in design @ axis]
        total = sum(z)
        w = [n * a - total for a in z]
        assert sum(w) == 0
        c = [0] * len(u)
        for k, i in zip(*obs.nonzero(), strict=True):
            c[i] += w[k] * int(obs[k, i])
        assert sum(c) == 0
        assert (
            sha256(np.asarray(c, dtype="<i8").tobytes()).hexdigest()
            == row["coefficients"]
        )
        optimum = check_attainment(HERE / f"{seed}-{label}-flow.npz", edges, c, row)
        mass = sum(map(abs, c)) // 2
        assert mass == row["positive"]
        measured = fsum(a * b for a, b in zip(w, y[slots] @ axis, strict=True))
        predicted = fsum(a * b for a, b in zip(w, design @ axis, strict=True))
        se = sqrt(
            sum(a * a for a in w)
            * np.linalg.norm(np.linalg.cholesky(cov).T @ axis) ** 2
        )
        limit = max(0.0, measured - Z * se)
        assert predicted <= surface * optimum / 2
        for key, value in (
            ("contrast", measured),
            ("prediction", predicted),
            ("se", se),
            ("lower_speed", 2 * limit / optimum),
            ("lower_span", limit / mass),
        ):
            assert row[key] == pytest.approx(value, rel=1e-10)


def test_tampered_certificates():
    # A valid solution may exceed int64 in its total even when each edge fits.
    edges = csr_matrix([[0, 1, 0], [1, 0, 1], [0, 0, 0]])
    k = 2**62
    c = np.array([-k, 0, k], dtype="<i8")
    flow = np.array([k, 0, k], dtype="<i8")
    g = np.array([0, 1, 2], dtype="<i8")
    assert speed.check(edges, c, flow, g) == 2**63
    for changed, price in (
        (flow.astype(float), g),
        (flow, g[:-1]),
        (flow[:-1], g),
        (flow + [1, 0, 0], g),  # wrong divergence by one
        (flow + [-1, -1, 0], g),  # balanced, negative return
        (flow + [1, 1, 0], g),  # balanced, suboptimal cycle
        (flow, g + [0, 1, 0]),  # same objective, infeasible price
        (flow, 0 * g),  # feasible price, dual gap
    ):
        with pytest.raises(ValueError):
            speed.check(edges, c, changed, price)
