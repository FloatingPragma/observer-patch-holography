"""One binary decision per launch from four terminal addresses."""

import json
from pathlib import Path
import numpy as np

from . import escape as e, reader
from ...research.free_records.box import cli

STOPS = tuple(range(4, 73, 4))
FIRST = dict(classical=4, real=12, imaginary=12)
LAST = 64
UNIT = 1000
PREC = 10**9


def labels(w):
    # Lexicographic order of (first L, second L, first U, second U).
    keys = np.column_stack([np.where(w == k)[1].reshape(-1, 2) for k in (5, 4)])
    _, code = np.unique(keys, axis=0, return_inverse=True)
    code = code.ravel()
    assert np.array_equal(np.bincount(code), np.full(2970, 28))
    return code


def measurements(mounted=False):
    effects = []
    controls = []
    for t, w, v, gap, floor, d, _ in e.stops(mounted, "release", STOPS):
        if t == STOPS[0]:
            order = labels(w).argsort()
            last_weak = w[w >= 4].reshape(-1, 4)[:, 3] == 5
            last_stock = w[w > 0].reshape(-1, 10)[:, 9]
            masks = np.array(
                [last_weak, last_stock == 4, last_stock == 5, gap, floor], float
            )
        gram = v.conj().transpose(0, 2, 1) @ v
        a = gram[order].reshape(2970, 28, 6, 6).sum(1)
        np.testing.assert_allclose(a.sum(0), np.eye(6), rtol=0, atol=1e-12)
        effects.append(a)
        frag = np.einsum("nak,a->nk", v[floor], d)
        controls.append(
            np.concatenate(
                [
                    (masks @ gram.reshape(-1, 36)).reshape(-1, 6, 6),
                    (frag.conj().T @ frag)[None],
                ]
            )
        )
    return np.array(effects), np.array(controls)


def bases(mode):
    a, b = np.eye(6)[:, :3], np.eye(6)[:, 3:]
    if mode == "classical":
        return np.stack((a, b))
    h = {"real": 1, "imaginary": 1j}[mode]
    return np.stack(((a + h * b) / np.sqrt(2), (a - h * b) / np.sqrt(2)))


def design(a, mode, steps=220):
    """Search over mixtures of adversarial inputs. No convergence assumption in verification."""
    from scipy.optimize import minimize

    times = np.array(STOPS)
    a = a[(times >= FIRST[mode]) & (times <= LAST)]
    t, n = a.shape[:2]
    p = (
        np.array([z.conj().T @ a @ z for z in bases(mode)])
        * np.array([1, -1])[:, None, None, None, None]
    )
    p = np.ascontiguousarray(p.transpose(0, 1, 3, 4, 2).reshape(2 * t * 9, n))
    norm = np.maximum(np.abs(p).sum(0) / (t * 6), 1e-16)

    def compare(x):
        b = x.view(np.complex128).reshape(-1, 3, 3)
        r = b @ b.conj().transpose(0, 2, 1)
        h = np.vdot(b, b).real
        u = (r.conj().reshape(-1) @ p).real / h
        y = np.clip(u / limit, -1.0, 1.0)
        loss = y @ (u - 0.5 * limit * y)
        grad = (p @ y).reshape(2 * t, 3, 3)
        g = 2 * ((grad - (y @ u) * np.eye(3)) @ b) / h
        return loss, g.reshape(-1).view(float), y

    x = np.tile(np.eye(3, dtype=complex).ravel(), 2 * t).view(float)
    best = -np.inf
    for beta in (0.05, 0.01, 0.003, 0.001):
        limit = beta * norm
        out = minimize(
            lambda x: compare(x)[:2],
            x,
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=steps, ftol=1e-11),
        )
        x = out.x
        y = np.rint(compare(x)[2] * UNIT).astype(int)
        lower = np.linalg.eigvalsh((p @ y).reshape(-1, 3, 3)).min()
        if lower > best:
            best, weights = lower, y
    return weights.tolist()


def bank(a):
    return np.rint(reader.measure(a) * PREC).astype(int).tolist()


def pair_design(a):
    """Propose a smaller table using only the two negative addresses."""
    from scipy.optimize import linprog

    p = np.array([z.T @ a[: STOPS.index(LAST) + 1] @ z for z in bases("classical")])
    # Start with sharp minority launches, add adverse eigenvectors as needed.
    u = np.broadcast_to(np.eye(3), p.shape[:2] + (3, 3))
    worst = np.zeros(p.shape[:2])
    target = 1.0
    rows, rhs = [], []
    for step in range(50):
        for cl, t in np.ndindex(*worst.shape):
            if step and worst[cl, t] >= target - 1e-7:
                continue
            for x in u[cl, t] if not step else [u[cl, t, :, 0]]:
                z = ((x.conj() @ p[cl, t]) @ x).real
                rows.append(np.r_[z if cl else -z, 1])
                rhs.append(cl)
        lp = linprog(
            np.r_[np.zeros(66), -1], np.array(rows), np.array(rhs), bounds=(0, 1)
        )
        assert lp.success
        target = lp.x[-1]
        h = np.einsum("stijk,i->stjk", p, lp.x[:-1])
        h[1] = np.eye(3) - h[1]
        vals, u = np.linalg.eigh(h)
        worst = vals[:, :, 0]
        if target - worst.min() < 1e-6:
            break
    return np.rint((2 * lp.x[:-1] - 1) * UNIT).astype(int).tolist()


def trial(a, weights, mode):
    y = np.array(weights)
    assert y.shape == (a.shape[1],) and y.dtype.kind == "i" and max(abs(y)) <= UNIT
    # Probability of guessing the first member of the requested basis pair.
    decision = np.einsum("tijk,i->tjk", a, (1 + y / UNIT) / 2)
    z0, z1 = bases(mode)
    correct = np.stack(
        (z0.conj().T @ decision @ z0, np.eye(3) - z1.conj().T @ decision @ z1), axis=1
    )
    minima = np.linalg.eigvalsh(correct)[:, :, 0]
    return dict(
        weights=weights,
        first=FIRST[mode],
        minima=minima.tolist(),
        guess_first=bank(decision),
    )


def read(mounted=False, redesign=False):
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    chart = e.m.route(12, mounted)
    raw = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())
    assert manifest == raw["manifest"] and all(raw[k] == v for k, v in chart.items())
    a, controls = measurements(mounted)
    readers = {}
    saved = (
        {}
        if redesign
        else json.loads(Path(__file__).with_suffix(".json").read_bytes())["readers"]
    )
    for mode in FIRST:
        weights = design(a, mode) if redesign else saved[mode]["weights"]
        readers[mode] = trial(a, weights, mode)
    pairs = a.reshape(len(STOPS), 66, 45, 6, 6).sum(2)
    weights = pair_design(pairs) if redesign else saved["pair"]["weights"]
    readers["pair"] = trial(pairs, weights, "classical")
    tests = {}
    for name, x in zip(
        ("weak_L", "last_U", "last_L", "gap", "floor", "both"),
        controls.transpose(1, 0, 2, 3),
        strict=True,
    ):
        tests[name] = dict(
            N=np.linalg.eigvalsh(x[:, :3, :3])[:, [0, -1]].tolist(),
            P=np.linalg.eigvalsh(x[:, 3:, 3:])[:, [0, -1]].tolist(),
        )
    return dict(
        manifest=manifest,
        **chart,
        counts=list(STOPS),
        last_design_count=LAST,
        weight_unit=UNIT,
        probability_unit=PREC,
        readers=readers,
        controls=tests,
    )


if __name__ == "__main__":
    cli(read, __file__)
