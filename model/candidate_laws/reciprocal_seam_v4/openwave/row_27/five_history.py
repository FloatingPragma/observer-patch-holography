"""Stationary five-holder sources and the two end observers' tag histories."""

from functools import lru_cache
import json
from pathlib import Path

from flint import acb_mat, arb, ctx
import numpy as np

from ..row_26 import five_reference as five, exterior_balance as e
from . import five_signal as signal

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
STOPS = signal.STOPS + ((4, 22), (0, 23), (4, 26), (0, 27), (4, 30), (0, 31))
# Increments in p, h, Q, a. p is the common adjacent odd rate.
DIRECTIONS = {
    "source": ((0, 0, 1, 0), 64),
    "far": ((0, 1, 0, 0), 32),
    "sign": ((0, 0, 0, 1), 128),
    "hidden": ((279, -1287, 603, -443), 603 * 128),
}


@lru_cache(maxsize=1)
def mixtures():
    """Reweight the same four periodic modes and uniform preparation."""
    with ctx.workprec(384):
        cols = [
            r for stock, centres in five.MODES for r in five.columns(stock, centres)
        ]
        cols.append([arb(1) / 3, arb(1) / 3, arb(0), arb(1) / 27, arb(1)])
        # Transform the chirality column back to the observable Q.
        mat = acb_mat(
            [[x, h, 2 * x + h + d, a, w] for x, h, d, a, w, *_ in cols]
        ).transpose()
        assert abs(mat.det()) > 0
        beta = 2 * arb(2).log() / 3
        k = arb(3).sqrt() / 2
        lo, hi, last = [(-beta * x).exp() for x in (arb(3) / 2 - k, arb(3) / 2 + k, 3)]
        z = 10 + 8 * (lo + hi) + last
        p = (4 * (lo + hi) + last) / z
        q = 3 * p + 8 * k * (hi - lo) / z
        target = acb_mat([[x] for x in (p, p, q, last / z, 1)])

        def solve(v):
            y = mat.solve(v)
            assert all(
                y[i, 0].imag.contains(0)
                and y[i, 0].real > arb(".005")
                and y[i, 0].real.rad() < arb("1e-18")
                for i in range(5)
            )
            return tuple(float(y[i, 0].real) for i in range(5))

        out = {"reference": solve(target)}
        for name, (vec, n) in DIRECTIONS.items():
            shift = acb_mat([[arb(d) / n] for d in (*vec, 0)])
            for sign, suffix in [(-1, "minus"), (1, "plus")]:
                out[f"{name}_{suffix}"] = solve(target + sign * shift)
        return out


def inputs():
    # Only the initial triple survives replacing the two ends.
    frames = [(np.kron(np.kron(u, u), u), p) for u, p in e.frames()]
    base = []
    for z in five.modes():
        x = five.triple(z)
        base.append(sum(p * r @ x @ r.conj().T for r, p in frames))
    base.append(np.eye(27) / 27)
    for name, w in mixtures().items():
        yield name, np.einsum("i,ijk->jk", w, base)
    for name, x in five.inputs(five.middle()):
        if name != "reference":
            yield name, x


def effects():
    """Independent physical propagation, including each of the twelve tags."""
    order = np.arange(243).reshape((3,) * 5)
    swaps = [order.swapaxes(i, i + 1).ravel() for i in range(4)]
    u = np.eye(243, dtype=complex)
    rays = np.vstack([f.T for f in e.end.guide.bases()])
    for n in range(1, 32):
        idx = swaps[five.VISITS[(n - 1) % 4]]
        u = (u + 1j * u[idx]) / (1 + 1j)
        for site in (0, 4):
            if (site, n) not in STOPS:
                continue
            v = u.reshape(3, 27, 3, 3, 27, 3)
            if site == 0:
                v = v.transpose(2, 1, 0, 5, 4, 3)
            # Sender tag and terminal pass. The other end starts uniform.
            amp = np.einsum(
                "ra,aijbkc,rc->rijbk", rays.conj(), v, rays, optimize=True
            ).reshape(12, -1, 27)
            yield (site, n), amp.conj().transpose(0, 2, 1) @ amp / 3


def statistics():
    labels = np.arange(27).reshape(3, 3, 3)
    eye = np.eye(27)
    x, y, h = [
        (eye - eye[labels.swapaxes(i, j).ravel()]) / 2
        for i, j in ((0, 1), (1, 2), (0, 2))
    ]
    c = x + y + h
    return np.array([eye, x, y, h, c + 2j * (x @ y - y @ x), c @ (2 * c - 3 * eye) / 9])


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def report():
    ops = statistics()
    effects_by_stop = dict(effects())
    recorded = np.stack([effects_by_stop[idx] for idx in STOPS])
    rows = {}
    for name, x in inputs():
        v = np.einsum("kij,ji->k", ops, x).real
        hit = np.einsum("abij,ji->ab", recorded, x).real
        rows[name] = dict(
            moments=pack(v),
            matches=pack(hit.mean(axis=1)),
            tag_rates=pack(hit)
            if name in {"reference", "sum", "difference", "dephased"}
            else None,
        )
    return dict(
        level=2,
        seed=2026120113,
        holders=list(five.SITES),
        visits=list(five.VISITS),
        scale=UNIT,
        stops=[list(x) for x in STOPS],
        weights={n: pack(w) for n, w in mixtures().items()},
        records=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
