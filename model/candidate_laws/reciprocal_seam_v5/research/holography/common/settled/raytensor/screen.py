"""One receiver journal for translated and overlapping apertures on the v5 fork."""

import argparse
import json
from fractions import Fraction as F
from math import asin, ceil, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import experiment, pairs, panel

HERE = Path(__file__).parent
SITES = HERE / "screen_sites.json"
SEED = 202612171451
TIME = 29
RADIUS = np.array([1 / 8, 1 / 8, 1 / 16, 1 / 16, 0.09])
TIP = np.array([0.5, 0.5, 0, sqrt(0.5)])
SIDE = np.array([1.0, -1, 0, 0]) / sqrt(2)
CENTRES = np.array(
    [
        [0, 0, 0, 1],
        TIP,
        TIP,
        TIP * cos(0.035) + SIDE * sin(0.035),
        TIP * cos(0.06) + SIDE * sin(0.06),
    ]
)


def chart(y):
    return np.column_stack([y, np.sqrt(1 - np.sum(y * y, axis=1))])


def ticket(sites):
    w = np.maximum(sites @ CENTRES.T - np.sqrt(1 - RADIUS**2), 0) / RADIUS
    return 3 * pi * w / sites[:, 3, None]


def terms(sites):
    x = sites[:, :3]
    return np.column_stack(
        [np.ones(len(x)), x, *(x[:, i] * x[:, j] for i, j in pairs.IJ)]
    )


def moments():
    """Receiver calibration only. Six angular directions integrate cubics."""
    ref = np.array([1, 0, 0, 0, *[int(i == j) / 6 for i, j in pairs.IJ]])
    result = [ref]
    z, weights = np.polynomial.legendre.leggauss(16)
    for c, r in zip(CENTRES, RADIUS, strict=True):
        x = c[:3]
        basis = np.column_stack([np.eye(3) - np.outer(x, x) / (1 + c[3]), -x])
        tips = np.vstack([basis, -basis])
        a = asin(r)
        t = (z + 1) * a / 2
        y = np.cos(t)[:, None, None] * c + np.sin(t)[:, None, None] * tips
        y = y.reshape(-1, 4)
        integrand = (terms(y) * y[:, 3, None]).reshape(len(z), 6, 10).mean(axis=1)
        radial = weights * (np.cos(t) - cos(a)) * np.sin(t) ** 2 / r
        result.append((48 * a / 2) * (radial @ integrand))
    return np.array(result)


def columns(y):
    masks = np.column_stack([np.ones(len(y)), ticket(y)])
    return np.einsum("ni,nj->ijn", masks, terms(y))


def refine(matrix, rhs):
    weights = np.linalg.lstsq(matrix, rhs, rcond=None)[0]
    for _ in range(3):
        residual = rhs - matrix @ weights
        weights += np.linalg.lstsq(matrix, residual, rcond=None)[0]
    return weights


def calibrate():
    """Optional positive cubature search. Replay uses the frozen solution."""
    from scipy.optimize import linprog

    rng = np.random.default_rng(171221)

    def unit(n):
        u = rng.normal(size=(n, 3))
        return u / np.linalg.norm(u, axis=1)[:, None]

    sites = [chart(unit(300) * 0.765)]
    for c, r in zip(CENTRES, RADIUS, strict=True):
        x = c[:3]
        basis = np.column_stack([np.eye(3) - np.outer(x, x) / (1 + c[3]), -x])
        t = asin(r) * rng.uniform(size=(450, 1)) ** (1 / 3)
        sites.append(np.cos(t) * c + np.sin(t) * (unit(len(t)) @ basis))
    y = np.vstack(sites)
    m = moments()
    scale = m[:, :1, None]
    a = (columns(y) / scale).reshape(-1, len(y))
    b = (m / m[:, :1]).ravel()
    sol = linprog(
        np.zeros(len(y)),
        A_eq=a,
        b_eq=b,
        bounds=(0, None),
        options={"primal_feasibility_tolerance": 1e-10},
    )
    assert sol.success, sol.message
    sel = sol.x > 0
    w = refine(a[:, sel], b)
    assert w.min() > 0 and np.max(abs(a[:, sel] @ w - b)) < 1e-10
    return np.column_stack([y[sel, :3], w])


def check(rows):
    y = chart(rows[:, :3])
    a = rows[:, 3]
    m = moments()
    assert a.min() > 0 and np.max(abs((columns(y) @ a - m) / m[:, :1])) < 2e-10
    assert y[:, 3].min() > sqrt(1 - 0.86**2)
    assert ticket(y).min() >= 0 and ticket(y).max() < 1
    gamma, *w = map(float, panel.settings()[-1].normal)
    assert np.all(abs(y[:, :3] @ w) < y[:, 3])
    assert np.all(RADIUS * gamma + abs(CENTRES[:, :3] @ w) < CENTRES[:, 3])
    assert np.all(RADIUS * (9 * pi**2 + 1) < 6 * pi * CENTRES[:, 3])
    v, weights, _ = panel.design()
    k = (
        2
        / 7
        * (
            3 * (1 + y[:, :3] @ v.T) ** 2
            + np.outer(y[:, 3] ** 2, 1 - np.sum(v * v, axis=1))
        )
    )
    np.testing.assert_allclose(k @ weights, 1, rtol=0, atol=1e-12)
    np.testing.assert_allclose(a @ k, 1, rtol=0, atol=1e-12)
    return y, a, k


def journal_tickets(y):
    # The two masks use exactly the same uniform rank on each admitted offer.
    b = ticket(y)
    return np.round(np.column_stack([b, b / (3 * pi)]), 12)


def sample(rng, y, k, f, mixed, shuffle):
    _, table = pairs.latent(f, mixed)
    if shuffle:
        # Fresh independent preparation for the admission pilots only.
        k = np.ones_like(k)
    law = np.round(k @ np.asarray(table, float), 13)
    # n successes per receiver. Negative binomial failures stay in the ledger.
    n = ceil(F(2**40, 1) / f.gain**2)
    failures = rng.negative_binomial(n, 7 / 32, size=len(y))
    slots = []
    for j, gates in enumerate(journal_tickets(y)):
        edges = np.unique(np.r_[0, gates, 1])
        counts = rng.multinomial(n, np.diff(edges))
        records = []
        for high, m in zip(edges[1:], counts, strict=True):
            shown = np.flatnonzero(gates >= high).tolist()
            if not shown:
                records.append([[], int(m)])
                continue
            pos, neg = law[j, :2]
            both = (1 - pos - neg) / 2
            probs = np.array([pos, neg, both, pos, neg, both]) / 2
            hist = rng.multinomial(m, np.r_[probs, 1 - probs.sum()])
            # H sees separate D/B/blank histograms. Private coupling is omitted.
            answers = pairs.public(hist[None, :])[:, 0, :]
            records.append([shown, answers.tolist()])
        slots.append(records)
    return {
        "offers_per_site": n,
        "misses": failures.tolist(),
        "journal": slots,
    }


def infer(game, y, a, f):
    n = game["offers_per_site"]
    gates = journal_tickets(y)
    delta = np.zeros_like(gates)
    for j, records in enumerate(game["journal"]):
        size = 0
        for shown, entry in records:
            if not shown:
                size += entry
                continue
            labels = np.asarray(entry)
            assert labels.shape == (2, 3) and labels.min() >= 0
            assert labels[0].sum() == labels[1].sum()
            size += labels[0].sum()
            delta[j, shown] += labels[1, 2] - labels[0, 2]
        assert size == n
    d = float(f.gain)
    x = float(f.normal[0])
    upper = min(1, d * (x + sqrt(x * x - 1)))
    scale = 18 / d**2
    estimates = scale * (a @ delta) / n
    # Only sites with positive admission to this disclosure affect its bound.
    maxweight = np.max(a[:, None] * (gates > 0), axis=0)
    widths = scale * (
        sqrt(upper**2 + 2e-13) * np.sqrt(2 * TIME * (a**2 @ gates) / n)
        + 4 * TIME * maxweight / (3 * n)
        + 1.1e-13 * (a @ gates)
        + 5.1e-13 * upper**2
    )
    return np.column_stack([estimates, widths])


def forecast(f, mixed, shuffle):
    # Independent of the aperture masks. Use only the tilted signal and area law.
    n = np.asarray(f.normal, float)
    u = np.zeros(3) if mixed else np.array([0.6, 0.8, 0])
    b = u + n[1:] * (1 + n[1:] @ u / (1 + n[0]))
    if shuffle:
        b *= 0
    h = CENTRES[:, 3] * ((b @ b) / 6 - (CENTRES[:, :3] @ b) ** 2) / 7
    area = (4 / 5) * np.sqrt(1 - RADIUS**2) * RADIUS**4 * h
    return np.r_[area, area / (3 * pi)]


def run():
    from . import uniform

    rows = np.asarray(json.loads(SITES.read_text()))
    y, a, k = check(rows)
    v, _, _ = panel.design()
    native = np.stack([uniform.gate(x, v) for x in y[:, :3]]) / float(uniform.P)
    np.testing.assert_allclose(native, k, atol=1e-12, rtol=0)
    f = panel.settings()[-1]
    rng = np.random.default_rng(SEED)
    result = {
        "seed": SEED,
        "manifest": panel.sky.registration()["manifest"],
        "gain": str(f.gain),
        "addresses": len(y),
    }
    for name, mixed, shuffle in [
        ("ray", False, False),
        ("mixture", True, False),
        ("shuffle", False, True),
    ]:
        game = sample(rng, y, k, f, mixed, shuffle)
        est = infer(game, y, a, f)
        game["per_million"] = (
            1e6 * np.column_stack([forecast(f, mixed, shuffle), est])
        ).tolist()
        result[name] = game
    return experiment.rounded(result)


def main():
    opts = argparse.ArgumentParser(description=__doc__)
    opts.add_argument("--write", action="store_true")
    opts.add_argument("--calibrate", action="store_true")
    args = opts.parse_args()
    if args.calibrate:
        rows = calibrate()
        check(rows)
        print(json.dumps(rows.tolist(), indent=2))
        return
    result = run()
    dest = HERE / "screen.json"
    if args.write:
        dest.write_text(
            json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
        )
    else:
        experiment.replay(result, json.loads(dest.read_text()))
    for name in ("ray", "mixture", "shuffle"):
        print(name, np.array(result[name]["per_million"]))


if __name__ == "__main__":
    main()
