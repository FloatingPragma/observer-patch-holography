"""Compare a cap's electric differences at three modular delays."""

import argparse
import json
from pathlib import Path
import sys

from ..static_cap import replay
import numpy as np

HERE = Path(__file__).resolve().parent
TIMES = np.arange(3) * np.arccosh(2) / (2 * np.pi)
PAIRS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
COLUMNS = ["00", "++", "--", "0+", "0-", "+-"]


def probe(d, z, x, theta):
    """A transverse derivative determined only by the sky, including a stable tie rule."""
    y = np.cross(z, x)
    centre = z * np.cos(theta) + x * np.sin(theta)
    tangent = x * np.cos(theta) - z * np.sin(theta)
    k = np.argsort(-np.round(d @ centre, 11), kind="stable")[:12]
    a, b = d[k] @ tangent, d[k] @ y
    rows = np.array([np.ones_like(a), a, b, a * a, b * b, a * b])
    w = np.zeros(len(d))
    target = [0, 0, 1, 0, 0, 0]
    w[k] = np.linalg.lstsq(rows, target, rcond=None)[0]
    np.testing.assert_allclose(rows @ w[k], target, atol=1e-10)
    return w


def electric_paths(cap, w):
    """Express every zero-sum probe using only interior seam differences."""
    idx = {face: i for i, face in enumerate(cap.faces)}
    edges = cap.model.bonds[cap.interior]
    a = np.zeros((len(idx), len(edges)))
    for j, (src, dst) in enumerate(edges):
        a[idx[src], j] += 1
        a[idx[dst], j] -= 1
    u = np.linalg.lstsq(a, w, rcond=1e-10)[0]
    np.testing.assert_allclose(a @ u, w, atol=1e-10)
    return len(edges)


def normalized(c):
    scale = np.sqrt(np.diag(c[0]))
    return np.asarray(c) / np.outer(scale, scale)


def direct(caps, cap, w):
    """Independent Cholesky reconstruction using the conditional covariance factors."""
    v = cap.model.vac
    ar, br = v.A_rows(cap.faces), v.B_rows(cap.faces)
    x, p = caps.reduced_covariances(ar, br, v.gauge)
    a = np.linalg.cholesky(x)
    if v.gauge:
        h = caps._householder(len(ar))
        ar = caps.zero_sum_rows(h, ar)
        centre = br.sum(0)
        centre /= np.linalg.norm(centre)
        br = caps.zero_sum_rows(h, br)
        br -= np.outer(br @ centre, centre)
    # With A B^T = I and 2X = A A^T, R^T R = L^T P L - I/4.
    # Factor the small excess before squaring to resolve nearly pure modes.
    np.testing.assert_allclose(ar @ br.T, np.eye(len(a)), atol=1e-10, rtol=0)
    r = (br.T @ a - 0.5 * np.linalg.solve(a, ar).T) / np.sqrt(2)
    gram = a.T @ p @ a
    assert np.linalg.eigvalsh(gram).min() > 0.25 - 1e-10
    np.testing.assert_allclose(r.T @ r + 0.25 * np.eye(len(a)), gram, atol=1e-10, rtol=0)
    _, excess, ut = np.linalg.svd(r, full_matrices=False)
    sine = excess / np.hypot(0.5, excess)
    eps = 2 * np.arccosh(1 / np.maximum(sine, 1e-300))
    b = ut @ (a.T @ w)
    return normalized([b.T @ ((sine * np.cos(eps * s))[:, None] * b) for s in TIMES])


def acquire(caps, model, place):
    z, x = place["centre"], place["tangent"]
    cap = caps.Cap(model, z, np.pi / 2)
    d = model.dirs[cap.faces]
    w = np.column_stack([probe(d, z, x, t) for t in [0, np.pi / 6, -np.pi / 6]])
    seams = electric_paths(cap, w)
    red = cap.reduce()
    ww = caps.zero_sum_rows(red.v, w) if red.gauge else w
    b = red.ya.T @ (red.ra @ ww)
    sine = red.sin * red.resolved
    c = [b.T @ ((sine * np.cos(red.eps * s))[:, None] * b) / 2 for s in TIMES]
    reading = normalized(c)
    omitted = red.rho_floor * np.max((b * b).sum(axis=0) / (2 * np.diag(c[0])))
    assert omitted < 1e-6
    # If |dC_ij| <= e sqrt(C_ii C_jj), normalization changes by <= 2e/(1-e).
    np.testing.assert_allclose(reading, direct(caps, cap, ww), rtol=0.0, atol=1e-4)
    return (
        reading,
        d,
        w,
        dict(
            centre=place["name"],
            faces=len(d),
            seams=seams,
            share=cap.share,
            unresolved_bound=2 * omitted / (1 - omitted),
            variance=np.diag(c[0]),
            support=[cap.faces[np.flatnonzero(v)] for v in w.T],
        ),
    )


def continuum(d, w, z, exponent):
    k = np.any(w != 0, axis=1)
    q, weights = d[k], w[k]
    h = q @ z
    assert h.min() > 0
    return normalized(
        [
            weights.T
            @ (1 - q @ q.T + np.outer(h, h) * (1 + np.cosh(2 * np.pi * s)))
            ** (1 - exponent)
            @ weights
            for s in TIMES
        ]
    )


def columns(v):
    return np.stack([v[:, i, j] for i, j in PAIRS], axis=0)


def ceiling(x, y, p=1.5):
    """Largest allowed third reading for a point probe at any real distance."""
    return x * (2 * (x / y) ** (1 / p) - 1) ** (-2 * p)


def infer(v, p=1.5):
    x, y, z = columns(v).T
    g = 2 * x ** (-1 / p) - 1
    distances = np.arccosh(g[3:])
    inc = y ** (-1 / p) - x ** (-1 / p)
    late = z ** (-1 / p) - x ** (-1 / p)
    return dict(
        increments=np.stack([inc, late], axis=1),
        held_second=(x ** (-1 / p) + 4 * inc[0] * (1 + inc[0])) ** (-p),
        any_range_ceiling=ceiling(x, y, p),
        inferred_distances=distances,
        nonadditivity=distances[2] - distances[:2].sum(),
        implied_pole_lapses=1 / g[3:5],
        implied_area_fractions=1 - g[3:5] ** -2,
    )


def measure(archive=None):
    wiring, source = replay.wire(archive)
    # These Collider modules import one another by bare name. Other model tests
    # use the same names, so keep their cached modules out of this import.
    names = ("caps", "chart", "control", "screen", "vacuum")
    saved = {name: sys.modules.pop(name) for name in names if name in sys.modules}
    sys.path.insert(0, str(replay.LDC))
    try:
        import caps
        import chart
        import control
        import screen
        import vacuum
    finally:
        sys.path.pop(0)
        for name in names:
            sys.modules.pop(name, None)
        sys.modules.update(saved)
    modules = [caps, chart, control, screen, vacuum]
    assert all(
        Path(m.__file__).resolve().parent == replay.LDC.resolve() for m in modules
    )
    banks = {}
    for label in ["registered", "full", "conformal", "minimal"]:
        if label in ["registered", "full"]:
            mesh = chart.build(wiring, full=label == "full")
            assert mesh.checks()["ok"]
            model = screen.screen_model(mesh)
            centres = screen.centres(model)
        else:
            model = control.round_sphere(3, mass2=0.25 if label == "conformal" else 0)
            centres = control.centres(model)
        bank = []
        for place in centres:
            v, d, w, out = acquire(caps, model, place)
            for p in [1.5, 2.0]:
                finite = continuum(d, w, place["centre"], p)
                out[str(p)] = dict(**infer(v, p), same_aperture=columns(finite))
            out["responses"] = columns(v)
            bank.append(out)
        banks[label] = bank
    return dict(
        release=replay.RELEASE,
        run_manifest_sha256=replay.PIN,
        archive_sha256=source,
        instruments={m.__name__: replay.sha(Path(m.__file__)) for m in modules},
        delays=TIMES,
        rows=COLUMNS,
        banks=banks,
    )


def portable(x):
    if isinstance(x, dict):
        return {k: portable(v) for k, v in x.items()}
    if isinstance(x, (list, np.ndarray)):
        return [portable(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.9g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


def verify(current, saved):
    if isinstance(saved, dict):
        assert current.keys() == saved.keys()
        for key in saved:
            verify(current[key], saved[key])
    elif isinstance(saved, list):
        for a, b in zip(current, saved, strict=True):
            verify(a, b)
    elif isinstance(saved, float):
        if not np.isclose(current, saved, rtol=1e-6, atol=2e-8):
            raise AssertionError((current, saved))
    else:
        assert current == saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = portable(measure(replay.MOUNT if args.mounted else None))
    path = HERE / "record.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        verify(data, json.loads(path.read_text()))
