"""An extremal vertical second moment, fixed by the independent participant survey."""

from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path
from flint import arb, ctx
import numpy as np

from . import moving_source as m, regional_labels as rl

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**7


@lru_cache(maxsize=1)
def heights():
    """Prove the two bounding heights for every guide site by supporting planes."""
    names, ids, grid, error = m.survey()
    with ctx.workprec(160):
        a, b = (((1 + sign / arb(5).sqrt()) / 2).sqrt() for sign in (1, -1))
        den = 2 * m.slab.S
        points = {}
        for name, row in zip(names, grid, strict=True):
            x, z, y, w = (
                arb(int(v), int(e)) / den for v, e in zip(row, error, strict=True)
            )
            points[int(name)] = (a * x, b * y + a * w, b * z)

        def section(triangle, direction, selected):
            # z(x,y) is an affine form on the supporting triangle. Bound every
            # other point strictly on the inward side before using its section.
            (x, y, z), (x1, y1, z1), (x2, y2, z2) = (points[k] for k in triangle)
            det = (x1 - x) * (y2 - y) - (x2 - x) * (y1 - y)
            assert abs(det) > 1

            def evaluate(point):
                u, v, h = point
                r = ((u - x) * (y2 - y) - (v - y) * (x2 - x)) / det
                s = ((x1 - x) * (v - y) - (y1 - y) * (u - x)) / det
                return (1 - r - s, r, s), z + (z1 - z) * r + (z2 - z) * s - h

            for k, p in points.items():
                if k not in triangle:
                    assert direction * evaluate(p)[1] > arb(".0001")
            for j in selected:
                weights, offset = evaluate(points[int(names[ids[j]])])
                assert min(weights) > arb(".03")
                assert direction * offset > 0 and offset.rad() < arb("1e-7")
                yield offset

        lo = [
            *section(m.BOTTOM[0], -1, [0, 4, 5]),
            *section(m.BOTTOM[1], -1, [1, 2, 3]),
        ]
        lo = [lo[j] for j in [0, 3, 4, 5, 1, 2]]
        hi = list(section(m.TOP, 1, range(6)))
        for j in [0, 1, 3, 4, 5]:
            assert lo[j] < lo[2] < hi[2] < hi[j]
        return lo, hi


def calibration():
    """Common extremes, Gibbs label slope and normalized height weights."""
    with ctx.workprec(160):
        lo, hi = heights()
        lower, upper = lo[2], hi[2]
        beta = (1 + lower * upper) * arb.pi() ** 2 / 8
        assert arb("1.20883") < beta < arb("1.20884")
        return lower, upper, beta, (upper / (upper - lower), -lower / (upper - lower))


@lru_cache(maxsize=1)
def reference():
    with ctx.workprec(1024):
        beta = calibration()[2]
        w, p = rl.solve(beta)
        weights = [v.real for v in w.entries()]
        signs = [v.real for v in p.entries()]
        assert all(z.imag.contains(0) for z in w.entries() + p.entries())
        assert all(t.rad() < arb(".00001") for t in weights + signs)
        assert min(weights) > arb(".0025")
        assert signs[2] - signs[0] > arb(".136")
        return weights, signs


def modes():
    """An independent floating-point spectral construction, before B."""
    columns = []
    for word, root in rl.MODES:
        words = np.array(sorted(set(permutations(tuple(map(int, word))))))
        ids = words @ 3 ** np.arange(5, -1, -1)
        f = np.eye(len(ids), dtype=complex)
        for j in (0, 2, 4, 1, 3):
            swapped = words.copy()
            swapped[:, [j, j + 1]] = words[:, [j + 1, j]]
            order = np.searchsorted(ids, swapped @ 3 ** np.arange(5, -1, -1))
            f = (f + 1j * f[order]) / (1 + 1j)
        vals, vec = np.linalg.eigh((0.5 - 1j) * f + (0.5 + 1j) * f.conj().T)
        (k,) = np.flatnonzero(abs(vals - root / 1e5) < 1e-5)
        y = np.zeros(729, complex)
        y[ids] = vec[:, k]
        columns.append(y)
    return np.stack(columns, axis=1)


def full_reference(cut):
    """Four interior slots after contracting the two ends. No Gibbs substitution."""
    w = np.array(list(map(float, reference()[0])))
    y = modes()
    if cut == "A":
        for j in (0, 2, 4):
            z = y.reshape((3,) * 6 + (3,))
            y = ((z + 1j * z.swapaxes(j, j + 1)) / (1 + 1j)).reshape(729, 3)
    else:
        assert cut == "B"
    z = y.reshape(3, 81, 3, 3).transpose(1, 0, 2, 3).reshape(81, 9, 3)
    bare = ((z * w[:3]).reshape(81, 27)) @ z.reshape(81, 27).conj().T
    out = w[-1] * np.eye(81, dtype=complex) / 81
    for g, p in m.e.frames():
        h = np.kron(g, g)
        frame = np.kron(h, h)
        out += p * frame @ bare @ frame.conj().T
    return out


def report():
    # Round for presentation only. The interval checks use no saved decimals.
    lo, hi = heights()
    lower, upper, beta, p = calibration()
    w, signs = reference()

    def pack(vec):
        return [round(float(s) * SCALE) for s in vec]

    return dict(
        level=4,
        seed=2026120113,
        manifest_sha256=m.act.MANIFEST,
        scale=SCALE,
        holders=m.act.HOLDERS,
        top=m.TOP,
        bottom=m.BOTTOM,
        below=pack(lo),
        above=pack(hi),
        height_weights=pack(p),
        second_moment=pack([-lower * upper])[0],
        beta=pack([beta])[0],
        components=rl.MODES,
        weights=pack(w),
        odd_before_B=pack(signs),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
