"""Compare ordinary and corrected branch costs with noisy traces alone."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import fair, records as r

TAU = np.log(5 * 142 * 2 * 2 / 0.01)
METHODS = ("ordinary", "corrected")


def instruments(inst, angle, *, electric=1.5):
    """Marginals and joint errors of the two linear projections of one meter."""
    V = inst["V"][:, :8]
    n = len(angle)
    C = np.zeros((n, 24, 24))
    C[:, :8, :8] = np.eye(8) * electric
    C[:, 8:16, 8:16] = C[:, 16:, 16:] = 3 * fair.balance.ALPHA * (V.T @ V)
    weight = (4 * np.cos(angle / 3) + 9 * np.cos(angle / 2)) / 25
    C[:, 8:16, 16:] = C[:, 16:, 8:16] = 3 * (V.T @ (weight[:, :, None] * V))
    val, M = np.linalg.eigh(C)
    if val.min() < -1.0e-10:
        raise ArithmeticError("joint meter covariance is indefinite")
    return C, M * np.sqrt(np.maximum(val[:, None, :], 0))


def forms(cal, trace):
    D = fair.cost_gradient(cal, np.eye(16).reshape(16, 2, 8), trace).reshape(16, 16)
    M = np.eye(24)[:16]
    F = np.eye(24)[np.r_[:8, 16:24]]
    H = (M.T @ D @ M - F.T @ D @ F) / 2
    return D, M, F, H


def excess(value, bound):
    return np.sign(value) * np.maximum(abs(value) - bound, 0)


def sample(cal, trace, x, y, d, C, root, capacity, scale=None):
    D, M, F, H = forms(cal, trace)
    b = d @ D @ F
    c = -np.sum(d * (d @ D), 1) / 2

    def value(z):
        dz = z @ H
        q = np.sum((dz + b) * z, 1) + c
        g = 2 * dz + b
        length = np.sum((g[:, None, :] @ root) ** 2, axis=(1, 2))
        a, other = z @ M.T, z @ F.T - d
        simple = np.sum((a - other) @ D * (a + other), 1) / 2
        np.testing.assert_allclose(q, simple, atol=1.0e-11)
        return q, length

    forecast, signal = value(x)
    actual, measured = value(y)
    A = root.transpose(0, 2, 1) @ H @ root
    np.testing.assert_allclose(np.trace(A, axis1=1, axis2=2), 0, atol=1.0e-12)
    frob2 = (A * A).sum((1, 2))
    np.testing.assert_allclose(
        frob2, np.trace(H @ C @ H @ C, axis1=1, axis2=2), atol=1.0e-12
    )
    norm = np.max(abs(np.linalg.eigvalsh(A)), 1)
    variance = signal + 2 * frob2
    if not np.all(variance > 0):
        raise ArithmeticError("constant branch statistic")

    def totals(w):
        return dict(
            actual=w @ actual,
            forecast=w @ forecast,
            capacity=abs(w) @ capacity,
            gradient=(w * w) @ measured,
            frob2=(w * w) @ frob2,
            norm=max(abs(w) * norm),
        )

    if scale is not None:
        capacity = capacity * scale / r.kg.ACTION
        w = excess(forecast, capacity) / variance
        return dict(retained=int(np.count_nonzero(w)), **totals(w))
    return [totals(forecast / variance), totals(np.sign(forecast))]


def radius(row, tau):
    t = np.sqrt(2 * tau)
    length = np.sqrt(row["gradient"]) + 2 * t * row["norm"]
    return t * length + 2 * np.sqrt(tau * row["frob2"]) + 2 * tau * row["norm"]


def limits(row):
    width = radius(row, TAU)
    scale = row["forecast"]
    return dict(
        **row,
        radius=width,
        lower=(row["actual"] - width) / scale,
        upper=(row["actual"] + width) / scale,
        ceiling=row["capacity"] / scale,
    )


def read(info, tape, *, scale=None):
    inst = r.kg.instrument(info)
    _, d = fair.terminal(info, tape)
    n = min(len(d) - 1, r.WIDTH)
    use = (d[:n] != 0).any(1)
    angles = -2 * r.kg.H * (d[:n][use] @ (inst["C"] * inst["sgn"]))
    C, root = instruments(inst, angles)
    P = inst["P"][:, :8]
    V = inst["V"][:, :8] * inst["sgn"][:, None]

    def lift(electric, rate):
        def projection(z):
            return ((2 * z[:, :, 1] - 3 * z[:, :, 3]) / 5) @ V

        return np.column_stack(
            (electric, projection(rate), projection(fair.turn(rate, angles)))
        )

    opening = (tape["lo"][1 : n + 1] + tape["hi"][1 : n + 1]) / 2
    y = lift((tape["close"][:n] + opening)[use] @ P / 2, tape["rate"][1 : n + 1][use])
    traces = []
    pred = r.independent(info, inst, tape["lo"][:n] - tape["hi"][:n], traces=traces)
    x = lift(pred[use, 0], np.array(traces)[use])
    shifts = np.column_stack((2 * d[:n][use] @ P, np.zeros((use.sum(), 8))))
    cal = r.drive.scales(inst)
    action = 6 * r.kg.H * r.kg.ACTION / cal[0]
    capacity = 2 * np.count_nonzero(d[:n][use], axis=1) * np.log(2) * action / np.pi
    if scale is not None:
        return {
            key: sample(cal, s, x, y, shifts, C, root, capacity, scale)
            for key, s in zip(METHODS, [1 / 3, 1], strict=True)
        }
    return dict(
        cuts=int(use.sum()),
        **{
            key: [limits(z) for z in sample(cal, s, x, y, shifts, C, root, capacity)]
            for key, s in zip(METHODS, [1 / 3, 1], strict=True)
        },
    )


def combine(rows):
    def one(name, j):
        items = [row[name][j] for row in rows]
        return limits(
            dict(
                norm=max(x["norm"] for x in items),
                **{
                    k: sum(x[k] for x in items)
                    for k in ("forecast", "actual", "capacity", "gradient", "frob2")
                },
            )
        )

    return dict(
        cuts=sum(x["cuts"] for x in rows),
        **{k: [one(k, j) for j in (0, 1)] for k in METHODS},
    )


def run(root):
    expected = json.loads((r.HERE / "fair.json").read_bytes())["cases"]
    cases = {}
    for panel, key, info, tape in r.receipts(root):
        row = read(info, tape)
        if expected[key]["paired"] != row["cuts"] or expected[key]["panel"] != panel:
            raise ValueError("wrong cuts")
        cases[key] = dict(panel=panel, **row)
        print(key, row["corrected"][0]["lower"], flush=True)
    if cases.keys() != expected.keys():
        raise ValueError("missing history")
    groups = {
        p: combine([x for x in cases.values() if x["panel"] == p])
        for p in ("original", "clock", "validation", "receivers")
    }
    groups["combined"] = combine(list(groups.values()))
    return dict(tau=TAU, groups=groups, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    result = run(parser.parse_args().root)
    (r.HERE / "capacity.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
