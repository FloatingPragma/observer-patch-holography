"""Check a conditional entropy limit using one receiver's meters through stop."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock_trial, trial_booking
from ..regular_ball import prospective
from . import capacity as cap, fair, records as r

FOCUS = ("L2-741175", "L2-806093")
PRIMARY = np.log(5 * 2 * 2 / 0.01)
ALL = np.log(5 * 170 * 2 / 0.01)
PIN = "a815c668be5ff4c8056e68fdbf9d22384717153ebca47e9e32edbd4c60fd2c0f"


def calculate(cal, factor, y, proxy, change, noise, root, hands, scale=None):
    D, M, F, H = cap.forms(cal, factor)
    left, right = y @ M.T, y @ F.T - change
    # The independent direction uses only the opening mean and midpoint transaction.
    gradient = (change @ D)[:, :8]
    predicted = (proxy * gradient).sum(1)
    if scale is not None:
        hands = hands * scale / r.kg.ACTION
        predicted = cap.excess(predicted, hands)
    weights = predicted / (gradient**2).sum(1)
    # Evaluate the difference also by a direct scalar wave calculation.
    v, _, (_, q, k, B, _, W, S) = cal

    def cost(z):
        Q = z[:, :8] / B
        U = r.kg.H * B / v * (r.kg.H * z[:, :8] / 2 - z[:, 8:] / k)
        return ((q * q * W + factor * S - 1) * Q**2 + W * U**2).sum(1) / 2

    gap = cost(left) - cost(right)
    np.testing.assert_allclose(
        gap, np.sum(((left + right) @ D) * (left - right), axis=1) / 2, atol=1.0e-11
    )
    b = (left @ D @ M - right @ D @ F) * weights[:, None]
    A = weights[:, None, None] * (root.transpose(0, 2, 1) @ H @ root)
    np.testing.assert_allclose(np.trace(A, axis1=1, axis2=2), 0, atol=1.0e-10)
    return dict(
        **({} if scale is None else {"retained": int(np.count_nonzero(weights))}),
        actual=weights @ gap,
        capacity=abs(weights) @ hands,
        gradient=np.sum((b[:, None, :] @ noise) * b[:, None, :]),
        frob2=np.sum(A * A),
        norm=np.max(abs(np.linalg.eigvalsh(A))),
    )


def read(info, tape, *, scale=None):
    gain, d = fair.terminal(info, tape)
    t = np.flatnonzero((d[:-1] != 0).any(1))
    if not len(t):
        raise ValueError("empty comparison")
    inst = r.kg.instrument(info)
    cal = r.drive.scales(inst)
    P = inst["P"][:, :8]
    V = inst["sgn"][:, None] * inst["V"][:, :8]
    proxy = ((tape["lo"][t] + tape["hi"][t]) / 2 + gain[t] - d[t]) @ P
    rotation = -2 * r.kg.H * (d[t] @ (inst["C"] * inst["sgn"]))
    noise, root = cap.instruments(inst, rotation, electric=3)
    rate = tape["rate"][t + 1]

    def magnetic(z):
        return (0.4 * z[:, :, 1] - 0.6 * z[:, :, 3]) @ V

    y = np.column_stack(
        (tape["close"][t] @ P, magnetic(rate), magnetic(fair.turn(rate, rotation)))
    )
    change = np.column_stack((2 * d[t] @ P, np.zeros((len(t), 8))))
    action = 6 * r.kg.H * r.kg.ACTION / cal[0]
    hands = 2 * np.count_nonzero(d[t], axis=1) * np.log(2) * action / np.pi
    return dict(
        cuts=len(t),
        **{
            key: calculate(cal, z, y, proxy, change, noise, root, hands, scale)
            for key, z in zip(cap.METHODS, [1 / 3, 1], strict=True)
        },
    )


def bounds(row, tau=ALL):
    out = dict(cuts=row["cuts"])
    for k in cap.METHODS:
        x = row[k]
        radius = cap.radius(x, tau)
        out[k] = dict(
            x, radius=radius, lower=x["actual"] - radius, upper=x["actual"] + radius
        )
    return out


def pool(rows):
    out = dict(cuts=sum(x["cuts"] for x in rows))
    for k in cap.METHODS:
        out[k] = {
            name: (max if name == "norm" else sum)(v[k][name] for v in rows)
            for name in ("actual", "capacity", "gradient", "frob2", "norm")
        }
    return bounds(out)


def run(root, extra):
    if trial_booking.digest(extra / "manifest.json") != PIN:
        raise ValueError("different replay")
    cases = {}

    def add(panel, key, info, tape):
        if key in cases:
            raise ValueError("repeated delivery")
        cases[key] = dict(panel=panel, **bounds(read(info, tape)))
        print(key, cases[key]["cuts"], flush=True)

    for args in r.receipts(root):
        add(*args)
    book = json.loads((extra / "manifest.json").read_bytes())
    chosen = r.receiver.frozen()[0]
    for key, row in book.items():
        info, tape, _ = clock_trial.read(extra, key, row)
        if key != chosen:
            add("extra", key, info, tape)
    if list(book) != prospective.KEYS or len(cases) != 168:
        raise ValueError("incomplete history")
    focus = {k: bounds(cases[k], PRIMARY) for k in FOCUS}
    groups = {
        name: pool(
            [
                row
                for row in cases.values()
                if row["panel"] != "selected" and (row["panel"] == "extra") == flag
            ]
        )
        for name, flag in [("earlier", False), ("extra", True)]
    }
    return dict(
        primary=PRIMARY, all=ALL, manifest=PIN, focus=focus, groups=groups, cases=cases
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("extra", type=Path)
    args = parser.parse_args()
    result = run(args.root, args.extra)
    (r.HERE / "history.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
