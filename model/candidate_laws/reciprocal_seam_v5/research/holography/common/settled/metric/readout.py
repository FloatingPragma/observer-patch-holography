"""The signed fork, its exterior predecessor, and a clock comparison in one opening."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import acos, pi, sqrt
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from ..pilot import transmission as pilot
from ..transverse import balls as survey

HERE = Path(__file__).resolve().parent
ARCH = HERE.parents[4] / "openwave/world/fork_archive.json"
BASE = 1600534000
ABCD = (730, 777, 731, 782)
E = 733
KEYS = (*ABCD, E)
EDGES = ((0, 4), (0, 1), (1, 3), (0, 2))
law = pilot.law


def family(sig):
    # Gram off-diagonals x=(rho-5)/4, y=1/2, z=(rho-2)/2.
    a, b, c, d = map(int, sig)
    return F(a) - F(5 * b, 4) + F(c, 2) - d, F(b, 4) + F(d, 2)


def projected(coords, i, j):
    return family(survey.signature(coords[KEYS.index(i)] - coords[KEYS.index(j)]))


def registration():
    rows = survey.rows()
    full = survey.contacts(rows)
    v, g = survey.charts(rows)
    raw = json.loads(ARCH.read_text())
    assert raw["manifest"] == survey.stream.PIN
    extract = {x[0] + raw["base"] - BASE: x for x in raw["rows"]}
    assert len(extract) == 12
    assert rows[204]["joined"]["k"].tolist() == [BASE + h for h in ABCD]
    assert pilot.check.verify("fork", rows[204]) == (0, "D")

    def edges(h):
        z = extract[h]
        b = bytes.fromhex(z[3])
        return {
            t + raw["base"] - BASE: (
                int.from_bytes(b[8 + 2 * i : 10 + 2 * i], "little"),
                z[5][i],
            )
            for i, t in enumerate(z[2])
            if z[5][i] != -128
        }

    # Cross-check both readers of the measured strict contact.
    assert edges(E)[730] == edges(730)[E] == (15, 0)
    assert extract[E][4] == 6 and extract[730][4] == 0
    assert max(d for d, _ in edges(E).values()) == 15
    assert all(f == 0 for _, f in edges(E).values())
    assert pilot.check.contacts(rows[204][0])[0] == (15, extract[E][6], 0, 2, 0)
    assert all(edges(E).get(h) is None for h in ABCD[1:])
    assert (
        edges(730)[777] == (27, 0)
        and edges(777)[782] == (28, 0)
        and edges(730)[731] == (31, 0)
    )
    subset = np.empty((3, 4), dtype=rows.dtype)
    names = list(extract)
    for i, k in enumerate(names):
        subset["joined"].reshape(-1)[i] = np.frombuffer(
            bytes.fromhex(extract[k][-1]), survey.stream.ROW
        )[0]
    versions, charts = survey.charts(subset)
    ids = [names.index(h) for h in KEYS]
    step = np.diff(g[:, :, survey.ROUTE], axis=2)
    refs = survey.independent_basis(step[2, :, 2], full)
    bases = step[2:, refs, 2]
    local = charts.reshape(4, 12, 3)
    coords = np.stack(
        [
            survey.coordinates(y - y[names.index(730)], bases[i % 2])
            for i, y in enumerate(local)
        ]
    )
    check = coords[:, ids]
    assert np.array_equal(versions.reshape(12, 7)[ids[:4]], v[204])
    assert np.array_equal(local[:, ids[:4]], g[:, 204])
    assert np.all(
        check[:, :4] == np.array([[0, 0, 0], [0, 0, -1], [0, 0, 1], [0, 0, -2]])
    )
    assert check[:, 4].tolist() == [[-1, 0, 1], [-2, -1, 1]] * 2
    active = []
    for i, h in enumerate(names):
        for t, (rank, _) in edges(h).items():
            if t in names and t > h:
                assert edges(t)[h][0] == rank
                for pts in coords:
                    assert family(survey.signature(pts[i] - pts[names.index(t)])) == (
                        1,
                        0,
                    )
                active.append([rank, h, t])
    assert len(active) == 11
    for j, pts in enumerate(check):
        expected = (
            [(1, 0), (3, 0), (1, 0), (7, 0)]
            if j % 2 == 0
            else [(1, 0), (4, -1), (0, 1), (9, -2)]
        )
        assert [projected(pts, E, h) for h in ABCD] == expected
    # Shortest contact distances from E. A missing two-step shortcut to D
    # would require a common neighbour, so inspect the complete lists.
    assert not set(edges(E)) & set(edges(782))
    return {
        "manifest": survey.stream.PIN,
        "sha256": {
            "archive": sha256(ARCH.read_bytes()).hexdigest(),
            "fork_rows": survey.PIN,
        },
        "roster": 204,
        "references": refs,
        "names": [BASE + h for h in KEYS],
        "steps": check.tolist(),
        "contacts": sorted(active),
        "versions": versions.reshape(12, 7)[ids].tolist(),
    }


def primary():
    """Condition on the sharp strict record before the last three comparisons."""
    results = law.primary([0, 0, 0, 0, 6], EDGES, [0] * 4)
    mass = Counter()
    for (w, f, t), amp in results.items():
        if f[0] != 0:
            continue
        assert w[4] == 5 and not any(f)
        assert sum(z == 4 for z in w) == 1
        p = F(1, 2 ** sum(abs(x - y) for _, _, x, y, _ in t))
        assert abs(float(p) - abs(amp) ** 2) < 1e-14
        mass[w.index(4)] += p
    assert mass == {i: F(1, 8) for i in range(4)}
    return mass


def release(h, swap=False):
    edges = EDGES if not swap else EDGES[:2] + EDGES[:1:-1]
    f = law.Sector(
        edges, dict(enumerate([4 * int(i == h) for i in range(4)] + [5])), [0] * 4
    )
    assert f.layers == ((0,), (1,), (2, 3))
    a, b, c = [expm(-1j * f._generator(t)) for t in f.layers]
    step = c @ b @ a
    v = step @ f.launch()
    site = np.array([w.index(5) for w in f.words])
    assert len(site) == 20
    data = []
    for arm in range(4):
        z = v * (site == arm)
        counts = [float(np.linalg.norm(z) ** 2)]
        for _ in range(4):
            z = step @ z
            counts.append(float(np.linalg.norm(z[site == 4]) ** 2))
        data.append(counts)
    return np.array(data)


def echoes():
    data = np.array([release(h) for h in sorted(primary())])
    assert np.max(abs(data - np.array([release(h, True) for h in range(4)]))) < 1e-13
    with ctx.workprec(192):
        p = pilot.coefficients(-3)[1].sqrt()
        r = 1 - p
        assert arb("0.49") < p < arb("0.51")
        first = [p * r * r, p * p * r, p * p * r, p**3]
        both = [p**2 * r * r, p**4 * r * r, p**4 * r, p**6 * r]
        for i, t in enumerate((1, 2, 2, 3)):
            assert np.max(abs(data[:, i, 0] - float(first[i]))) < 1e-13
            assert np.max(abs(data[:, i, t] - float(both[i]))) < 1e-13
            assert float(both[i]) > 0.007
            if t > 1:
                assert np.max(abs(data[:, i, 1:t])) < 1e-25
    sensitivity = np.ptp(data[:, :, 1:], axis=0)
    assert np.max(sensitivity) > 1e-4
    return {
        "first_hit": list(map(float, first)),
        "first_joint": list(map(float, both)),
        "elapsed_appointments": [1, 2, 2, 3],
        "followup": [[[round(t, 13) for t in col] for col in block] for block in data],
        "max_later_spread": round(float(np.max(sensitivity)), 12),
    }


def residual():
    with ctx.workprec(192):
        b = arb(2).sqrt()
        d = arb(5).sqrt()
        k = (b - 1) / (d - 1)
        errors = []
        for err, slope in [
            (arb(1) / 2 - k, 2 / (d - 1)),
            ((2 - b) / (1 + b), 3 / (1 + b)),
        ]:
            offset = 1 + err - slope
            miss = [
                offset + slope * r - t
                for r, t in zip((1, b, b, d), (1, 2, 2, 3), strict=True)
            ]
            assert all(abs(x) < err + arb("1e-48") for x in miss)
            assert 0 < err < arb(1) / 2
            errors.append(
                {"floor": float(err), "scale": float(slope), "offset": float(offset)}
            )
        return errors


def unfolding():
    """A mathematical sign readout as control, separate from the sharp law."""
    points = [[7, 7, a, b] for a in (-1, 1) for b in (-1, 1)]
    same = []
    signs = []
    for u in points:
        assert sum(x * x for x in u) == 100 and sum(u) >= 12
        same.append([x * x for x in u])
        signs.append([(u[0] + u[t]) ** 2 for t in (2, 3)])
    assert (
        len({tuple(row) for row in same}) == 1
        and len({tuple(row) for row in signs}) == 4
    )
    assert 2 * acos(3 / 5) / pi < 0.6
    return {
        "points_x10": points,
        "squared_x100": same[0],
        "max_radius": 2 * acos(3 / 5) / pi,
        "plus_channel_x200": signs,
    }


def sample(echo):
    rng = np.random.Generator(np.random.PCG64(2026121711))
    n = 1 << 24
    q = np.array(echo["followup"])[:, :, 1:]
    draws = rng.binomial(n, q)
    eps = 4 / sqrt(n)
    assert np.max(abs(draws / n - q)) < eps
    assert np.all(1 + (draws > 0).argmax(axis=2) == echo["elapsed_appointments"])
    i, j = np.unravel_index(np.ptp(q, axis=0).argmax(), q.shape[1:])
    assert np.ptp(draws[:, i, j] / n) > 2 * eps
    return {
        "seed": 2026121711,
        "per_bank": n,
        "margin": eps,
        "counts": draws.tolist(),
        "held": [ABCD[i], int(j + 1)],
        "held_probabilities": q[:, i, j].tolist(),
    }


def run():
    echo = echoes()
    return {
        **registration(),
        "echoes": echo,
        "counts": sample(echo),
        "uniform_error": residual(),
        "jacobi_floor": 3 / pi,
        "orthant_prediction": 2 * sqrt(2) / pi,
        "sign_control": unfolding(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    flags = parser.parse_args()
    result = run()
    out = HERE / "readings.json"
    doc = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if flags.write:
        out.write_text(doc)
    else:
        assert out.read_text() == doc
    print(result["echoes"]["first_joint"], result["uniform_error"])
