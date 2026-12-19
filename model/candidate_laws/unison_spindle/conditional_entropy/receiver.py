"""An independent cost and error calculation on the resolving four-word history."""

import json

import numpy as np

from ...chime import sphere
from .. import clock_trial
from ..diamond import records as r
from . import generate, stock, surface

KEY = "L2-824093"


def example(key=KEY):
    row = json.loads((generate.HERE / "spindle.json").read_bytes())[key]
    return clock_trial.read(generate.HERE / "sample/spindle", key, row)


def all_words(mesh, hi, edges, book):
    """Check every local word by the load rule, holding the preceding entries fixed."""
    by_id = {int(e): j for j, e in enumerate(edges)}

    def assign(a, b, z):
        q = (a + b) // 2
        return q + z * ((a + b) % 2), q + (1 - z) * ((a + b) % 2)

    initial = dict(zip(mesh.pair[edges[0]], book[edges[0], :2], strict=True))
    for e in edges[1:]:
        for i, home in enumerate(mesh.pair[e]):
            if home not in initial:
                initial[home] = book[e, i]
    result = []
    for w in stock.choices(len(edges)):
        loads = initial.copy()
        shifts = []
        digits = []
        for e in edges:
            i, j = mesh.pair[e]
            a, b = loads[i], loads[j]
            x, y = assign(a, b, w[by_id[e]])
            shifts.append(x - a)
            digits.append((a, b, x, y))
            loads[i], loads[j] = x, y
        if sorted(loads.values()) != sorted(initial.values()):
            raise ValueError("changed histogram")
        result.append((int(w[0] != hi), tuple(digits), shifts))
    quiet = [z for flag, z, _ in result if not flag]
    open_ = [z for flag, z, _ in result if flag]
    if len(set(quiet)) != 1 or len(set(open_)) != len(open_) or quiet[0] in open_:
        raise ValueError("changed multiplicities")
    return np.array(
        [next(s for f, _, s in result if not f)] + [s for f, _, s in result if f]
    )


def second(key=KEY):
    info, tape, _ = example(key)
    mesh, _, groups = stock.groups(info, tape)
    code = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    high = code[mesh.pair[:, 1], :, mesh.slot[:, 1]].T
    book = np.stack([high // 9 % 3, high // 27, high % 3, high // 3 % 3], axis=2)
    gain = book[:, :, 1] - book[:, :, 3]
    inst = r.kg.instrument(info)
    v, _, (_, q, k, B, _, W, S) = r.drive.scales(inst)
    P = inst["P"][:, :8]
    V = inst["sgn"][:, None] * inst["V"][:, :8]
    C = inst["C"] * inst["sgn"]
    h = r.kg.H
    # Express J as half a squared norm in the original raw noise coordinates.
    A = np.sqrt(q * q * W + S - 1) / B
    U = np.sqrt(W) * h * B / v
    T = np.block(
        [[np.diag(A), np.zeros((8, 8))], [np.diag(h * U / 2), np.diag(-U / k)]]
    )
    rows = []
    for children, (dates, edges, flags, _, cases, branches) in groups.items():
        for t, edge, flag, case, native in zip(
            dates, edges, flags, cases, branches, strict=True
        ):
            variants = all_words(mesh, flag, edge, book[t])
            np.testing.assert_array_equal(variants, native)
            np.testing.assert_array_equal(variants[case], gain[t, edge])
            # One reading, rotated in the four real channels by the two block angles.
            raw = tape["rate"][t + 1].ravel()
            electric = tape["close"][t] @ P
            opening = ((tape["lo"][t] + tape["hi"][t]) / 2 + gain[t]) @ P
            change = variants - variants[case]
            e = change @ P[edge]
            target = []
            maps = []
            for u, ang in zip(e, h * change @ C[edge], strict=True):
                w = np.column_stack(
                    [
                        0.4 * np.sin(ang / 3),
                        0.4 * np.cos(ang / 3),
                        0.6 * np.sin(ang / 2),
                        -0.6 * np.cos(ang / 2),
                    ]
                )
                M = (V.T[:, :, None] * w).reshape(8, -1)
                target.append(T @ np.r_[electric + u, M @ raw])
                maps.append(
                    np.block([[np.eye(8), np.zeros_like(M)], [np.zeros((8, 8)), M]])
                )
            # QR preserves all singular values, including the trace of the squared Hessian.
            stacked = np.vstack([T @ m for m in maps]) * np.sqrt(3)
            compression = np.linalg.qr(stacked.T, mode="r")
            weights = np.repeat([1.0] + [-1.0 / (len(e) - 1)] * (len(e) - 1), 16)
            quadratic = (compression * weights) @ compression.T / 2
            g = compression @ (np.ravel(target) * weights)
            score = np.dot(weights, np.ravel(target) ** 2) / 2
            b = T[:, :8].T @ T[:, :8] @ (e[0] - e[1:].mean(0))
            proxy = opening + (e[0] + e[1:].mean(0)) / 2
            coeff = b @ proxy / (b @ b)
            rows.append(
                (
                    coeff,
                    children,
                    score,
                    g @ g,
                    np.linalg.norm(quadratic),
                    max(abs(np.linalg.eigvalsh(quadratic))),
                )
            )
    w, children, gap, gradient, frob, norm = np.array(rows).T
    unit = children * np.log(2)
    pos, neg = np.maximum(w, 0), np.maximum(-w, 0)
    signed = pos / (unit @ pos) - neg / (unit @ neg)
    np.testing.assert_allclose(signed @ unit, 0, atol=1e-13)
    tau = surface.TAU

    def width(b):
        return (
            np.sqrt(2 * tau * ((signed**2) @ gradient))
            + 2 * np.sqrt(tau) * np.linalg.norm(signed * frob)
            + 6 * tau * max(abs(signed) * b)
        )

    return dict(
        key=key,
        cuts=len(w),
        delta=signed @ gap,
        width=width(frob),
        spectral_width=width(norm),
    )


if __name__ == "__main__":
    row = second()
    print(row)
    (generate.HERE / "second.json").write_text(json.dumps(row, indent=1) + "\n")
