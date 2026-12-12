"""Compare a public return and unselected distant readings on separate copies."""

import json
import sys
from pathlib import Path
from math import sqrt

import numpy as np

from ..private_signal import measure as prior

base = prior.base
src = base.local.src
HERE = Path(__file__).resolve().parent
ENTRY = 1e-7
STEP = 1e-7
VIS = 2e-5
WIDTH = 11
rd = base.rd


def bank(products, jump, visibility, directions=None):
    """Most negative direction for unit Euclidean length. Charge the actual l1 cost."""
    v = max(0, visibility - VIS)
    price = (max(0, abs(jump) - STEP) * v / 2) ** 2
    H = products - price
    value, axes = np.linalg.eigh(H)
    weights = axes[:, 0] / abs(axes[:, 0]).sum()
    projected = np.vdot(weights, H @ weights).real
    assert abs(projected - value[0] * np.linalg.norm(weights) ** 2) < 1e-12
    if directions is not None:
        v = weights * np.exp(-1j * np.angle(weights[0]))
        coords = np.stack((v.real, v.imag), axis=-1).round(7)
        q = coords @ np.array([1, 1j])
        q /= abs(q).sum()
        assert abs(np.vdot(q, H @ q).real - projected) < 2e-11
        directions.extend(coords.tolist())
    return -projected - ENTRY


def replacement_limit(s, target, observed, occupation):
    """Largest separable fraction allowed by the two readings (upper bound)."""
    # v0 * m <= v0-v + D + 2 sqrt(D * (1-v0^2 + m/s))
    z = max(0, target - observed + VIS) + occupation
    A = target**2
    B = 2 * target * z + 4 * occupation / s
    C = z**2 - 4 * occupation * (1 - A)
    return (B + sqrt(max(0, B**2 - 4 * A * C))) / (2 * A)


def impulse(f, j):
    # In a calibration copy, turn by exp(-i E_j / 18) at the first appointment.
    E = np.zeros(len(f.edges))
    phi = -f.c[j].copy()
    shifts = []
    for _ in range(WIDTH):
        shifts.append(E[j])
        phi -= f.c.T @ E / 3
        E += f.c @ (phi / f.area) / 3
    return np.asarray(shifts)


def run(mounted=False):
    chart, c, area, D, _, sha = src.chart(1, mounted)
    prev = prior.HERE / "result.json"
    old = json.loads(prev.read_bytes())
    assert sha == old["archive_sha256"] and old["manifest_sha256"] == src.PINS[0]
    prior.launches(chart)
    f = base.local.Field(c.toarray(), area, chart.seams, 1)
    x, y = [chart.seams.index(k) for k in base.tags.BIRTH]
    j = chart.seams.index(base.local.PAIR)
    D = D.toarray()
    inverse = D.T @ np.linalg.pinv(D @ D.T)
    grad = inverse @ D
    q = np.zeros(D.shape[0])
    q[list(base.tags.TIPS)] = 1
    q[[32, 17]] = -3
    assert not q.sum() and not c.getrow(y).nnz and abs(grad[x, y]) < 1e-11
    delta = 3 * grad[j, x]
    assert rd(delta) == old["delta"]
    voltage = (inverse @ q)[x]
    rate = (9 * grad[x, x] + 6 * voltage) / 108
    a = 3 * f.write[:, x]
    s = np.vdot(a, a).real
    times = np.arange(WIDTH)
    A = f.field[j] * f.phase[None, :] ** times[:, None]
    K = A @ A.conj().T
    shifts = impulse(f, j).round(12)
    lags = np.subtract.outer(times, times)
    imag = np.sign(lags) * 9 * shifts[abs(lags)]
    np.testing.assert_allclose(imag, K.imag, atol=6e-12, rtol=0)
    long = f.field[j] * f.phase[None, :] ** prior.SLOTS[:, None]
    G, w, P = base.design(long)
    rows = []
    for n in prior.WAITS:
        d = f.phase**n * a
        v0 = np.exp(-(np.linalg.norm(d - a) ** 2) / 2)
        z = v0 * np.exp(1j * (np.vdot(a, d).imag - n * rate))
        blank = np.round((1 + np.array([z.real, z.imag])) / 2, 12)
        vis = np.linalg.norm(2 * blank - 1)
        M = base.observe(A, delta, d)
        products = M + 1j * imag
        margins = [bank(products[:i, :i], delta, vis) for i in range(1, WIDTH + 1)]
        directions = []
        assert bank(products, delta, vis, directions) == margins[-1] > 0
        h = 2 * (long @ d).real
        score, weight = base.score(P, w, h / delta, base.observe(long, delta, d))
        assert abs(score) < 1e-9 and weight < 30000
        Dmax = prior.EPS
        assert 1e-9 + weight * base.EPS / 4 <= Dmax
        bound = replacement_limit(s, v0, vis, Dmax)
        # Mark the location. Keep all receiver products identical.
        assert bank(products, delta, 0) < 0
        # Keep a coherent source but supply the same midpoint to both arms.
        trial = (
            K
            + delta**2 / 4
            + np.outer(delta + 2 * (A @ d).real, delta + 2 * (A @ d).real) / 4
        )
        assert bank(trial, delta, np.exp(-s / 2)) < 0
        controls = []
        for other in (a, d * f.phase, 0 * d):
            check = base.score(P, w, h / delta, base.observe(long, delta, other))[0]
            assert abs(check - np.linalg.norm(other - d) ** 2 / 2) < 1e-9
            controls.append(rd(max(0, check)))
        rows.append(
            dict(
                age=n,
                directions=directions,
                blank=blank.tolist(),
                contrast=rd(vis),
                products=M[np.triu_indices(WIDTH)].tolist(),
                margins=[round(float(x), 13) for x in margins],
                score=rd(score),
                weight=rd(weight),
                separated_min=rd(s * (vis - VIS) ** 2 / 4),
                fraction_upper=rd(bound + 1e-8),
                stopped=controls[0],
                late=controls[1],
                silent=controls[2],
            )
        )
    return dict(
        release=old["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        prior_sha256=src.digest(prev),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        openings=old["openings"],
        receiver=old["receiver"],
        delta=rd(delta),
        pilot=shifts.tolist(),
        width=WIDTH,
        power=rd(s),
        rate=rd(rate),
        jump_error=STEP,
        visibility_error=VIS,
        ordered_error=ENTRY,
        occupation_upper=prior.EPS,
        long_product_error=base.EPS,
        midpoint_score=rd(s / 4),
        midpoint_contrast=rd(np.exp(-s / 2)),
        rows=rows,
    )


if __name__ == "__main__":
    result = run("--archive" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(file.read_bytes()) == result
    for row in result["rows"]:
        print(
            row["age"],
            row["contrast"],
            row["margins"][-2:],
            row["fraction_upper"],
            row["separated_min"],
            row["stopped"],
        )
