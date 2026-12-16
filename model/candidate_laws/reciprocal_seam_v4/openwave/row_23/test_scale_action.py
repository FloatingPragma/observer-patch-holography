"""Reserve the short-wave panels. Replay the native contacts on isolated triples."""

import json
from itertools import pairwise
from math import pi

from flint import arb, ctx
import numpy as np

from . import scale_action as a


RECEIPT = json.loads(a.OUT.read_bytes())


def test_registered_triples():
    src = a.source()
    path = src["path"][-8:]
    assert path == RECEIPT["holders"]
    saved = RECEIPT["controls"]["native"]["records"]
    for arm in src["settings"]:
        sector, ix = a.guide.guide(src, arm)
        obs = saved[f"{arm['pattern']}_{arm['f']}"]
        for i in range(6):
            sites = path[i : i + 3]
            edges = list(pairwise(sites))
            order = sorted(edges, key=sector.edges.index)
            fields = [sector.fluxes[ix[i]][sector.edges.index(k)] for k in order]
            tri = a.guide.dynamics.Sector(
                order, dict.fromkeys(sites, 0) | {sites[0]: 5}, fields
            )
            where = [
                next(
                    j for j, w in enumerate(tri.words) if w[tri.owners.index(name)] == 5
                )
                for name in sites
            ]
            for end, label in [(0, "left"), (2, "right")]:
                row = where[end]
                start = np.eye(3)[row]
                wait = int(sites[end] not in order[0])
                p = abs(tri.evolve(1 + wait, start)[where[1]]) ** 2
                r = abs(tri.evolve(3 + wait, start)[row]) ** 2
                assert abs(p - obs["hop"][i + end // 2]) < 1e-12
                assert abs(r - obs[label][i]) < 1e-12
        v = np.eye(8)[ix[4]]
        assert abs(abs(sector.evolve(5, v)[ix[4]]) ** 2 - obs["fifth"]) < 1e-12


def test_inferred_action():
    src = a.source()
    w = np.eye(7)[1] - np.eye(7)[2]
    z = np.eye(7)[3] - np.eye(7)[4]
    for name, saved in RECEIPT["controls"].items():
        study = a.study(src, name)
        records = study["records"]
        # Two prepared fields. Keep left checks beyond the first two triples blind.
        pair = {
            k: dict(
                hop=records[k]["hop"],
                left=records[k]["left"][:2],
                right=records[k]["right"],
            )
            for k in ("balanced_-1", "insert_-1")
        }
        kernel, centre, g, fee = a.calibrate(pair)
        np.testing.assert_allclose(kernel[0], saved["kernel"], atol=1e-12, rtol=0)
        assert abs(g - pi / 4) + abs(fee) < 1e-12
        assert (
            abs(
                study["held"]["uniform_0"]["predicted"]
                - saved["held"]["uniform_0"]["predicted"]
            )
            < 1e-12
        )
        for arm in src["settings"]:
            key = f"{arm['pattern']}_{arm['f']}"
            row = records[key]
            for label in row:
                np.testing.assert_allclose(
                    saved["records"][key][label], row[label], atol=1e-12, rtol=0
                )
            b, exchange, common = a.decode(row)
            assert max(abs(exchange - g)) + abs(common - g - fee) < 1e-12
            _, full = a.apparatus(src, arm, name)
            np.testing.assert_allclose(
                2 * b, np.diff(np.diag(full[0])), rtol=0, atol=1e-12
            )
            guess = centre + 3 * (arm["f"] + 1.5) * kernel @ a.WAVES[arm["pattern"]]
            mismatch = abs(a.fifth(guess, g, fee) - row["fifth"])
            if name != "hidden" or arm["pattern"] != "uniform":
                assert mismatch < 1e-12 and max(abs(guess - b)) < 1e-12
            elif arm["f"] == 0:
                assert mismatch > 0.00194
        real = np.eye(7)
        if name == "neighbours":
            real += 0.15 * (np.eye(7, k=1) + np.eye(7, k=-1))
        if name == "hidden":
            real += 0.15 * (np.outer(w, z) + np.outer(z, w))
            assert min(np.linalg.eigvalsh(real)) > 0.69
        for key, v in study["response"].items():
            x = a.WAVES[key.split("_")[0]]
            np.testing.assert_allclose(v["column"], real @ x / 108, rtol=0, atol=1e-12)
            assert abs(v["central"] - saved["response"][key]["central"]) < 1e-12


def test_error_constants():
    # Bound inverse derivatives on the entire neighbourhood used in the note.
    with ctx.workprec(128):
        p = arb("0.500 +/- 0.001")
        q = 1 - p
        t = arb("0 +/- 0.12")
        om = (q.sqrt() * t.cos()).acos()
        u = q.sqrt() * t.sin() / om.sin()
        v = t.cos() / (2 * q.sqrt() * om.sin())
        factor = om * om.cos() / om.sin()
        bt = u * u + factor * (1 - u * u)
        bp = -om * u / (2 * q) + v * u * (1 - factor)
        assert bt > arb(".72") and bt < arb(".85")
        assert abs(bp) < arb(".23")
        assert abs((bt - 1) / (2 * (bt + 1))) < arb(".09")
        assert abs(2 * bp / (1 + bt)) < arb(".3")
        assert abs(bp / (1 + bt)) < arb(".15")
        gt = p.sqrt() * u * (1 - factor) / om.sin()
        gp = om / (2 * p.sqrt() * om.sin()) + p.sqrt() * v * (1 - factor) / om.sin()
        assert abs(gt) * 12 + abs(gp) < 3
        # Differentiate the cosine with respect to the outer and middle hops.
        ang = arb("0.79 +/- 0.27")
        cos_a = ang.cos()
        outer, middle = p, p
        scale = 2 * outer * (1 - outer) * (1 - middle).sqrt()
        dx = 2 * (outer * (1 - middle) - (1 - outer)) / scale
        dx -= cos_a * (1 / outer - 1 / (1 - outer))
        dy = -outer * outer / scale + cos_a / (2 * (1 - middle))
        assert (abs(dx) + abs(dy) + 1 / scale) / ang.sin() < 15
        for item in RECEIPT["controls"].values():
            for row in item["records"].values():
                assert all(0.4991 < x < 0.5009 for x in row["hop"])
                b, exchange, _ = a.decode(row)
                w = np.hypot(b, exchange)
                theta = np.arctan2(b * np.sin(w) / w, np.cos(w))
                assert max(abs(theta)) < 0.08
                for j in range(6):
                    m, n = row["hop"][j : j + 2]
                    for x, y, k in ((m, n, "left"), (n, m, "right")):
                        angle = a.angle(x, y, row[k][j])
                        assert 0.524 < angle < 1.05


def test_nonperiodic_step_and_unknown_fee():
    # Planted action with unequal exchanges but one common active diagonal.
    # No profile label, bare field coefficient or exchange value enters decode.
    b = np.array([0.03, -0.018, -0.006, 0.037, 0.021, 0.005, -0.003])
    g = np.linspace(0.65, 0.77, 7)
    common = 0.79
    turns = []
    for i in range(7):
        h = np.diag(np.r_[0, 2 * b.cumsum()])
        h[i : i + 2, i : i + 2] += [[common, -g[i]], [-g[i], common]]
        turns.append(a.expm(-1j * h))
    rates = dict(
        hop=[abs(u[i + 1, i]) ** 2 for i, u in enumerate(turns)],
        left=[abs((u @ v @ u)[i, i]) ** 2 for i, (u, v) in enumerate(pairwise(turns))][
            :2
        ],
        right=[
            abs((v @ u @ v)[i + 2, i + 2]) ** 2
            for i, (u, v) in enumerate(pairwise(turns))
        ],
    )
    steps, exchange, active = a.decode(rates)
    np.testing.assert_allclose(steps, b, rtol=0, atol=1e-12)
    np.testing.assert_allclose(exchange, g, rtol=0, atol=1e-12)
    assert abs(active - common) < 1e-12


def test_invisible_positive_price():
    src = a.source()
    for row in src["settings"]:
        sector, ix = a.guide.guide(src, row)
        order = [sector.edges.index(e) for e in pairwise(src["path"][-8:])]
        x, y, z = np.asarray(sector.fluxes)[np.ix_(ix, order)].T[[0, 1, 4]]
        assert np.all((x + y) ** 2 + (y + z) ** 2 + (x - z) ** 2 == 18)
