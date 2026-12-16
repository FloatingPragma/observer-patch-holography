"""A sharp entropy interval under both uniform exterior comparisons."""

from itertools import combinations
import json
from pathlib import Path

from flint import fmpz_mat, fmpq, fmpq_mat
import numpy as np

from .crossing_bit import INPUTS, matched, launch_directions
from .shared_source import R

OUT = Path(__file__).with_suffix(".json")
EYE = fmpz_mat(np.eye(40, dtype=int).tolist())


def lift(x):
    block = np.block([[x.real, -x.imag], [x.imag, x.real]])
    assert np.max(np.abs(block)) < 2**52 and np.array_equal(block, np.rint(block))
    return fmpz_mat(block.astype(int).tolist())


def trace(mat):
    return sum(mat[i, i] for i in range(40))


def basis():
    y = np.array(matched().transpose().tolist(), int).reshape(4, 2, 20, 20)
    mats = [lift(a + 1j * b) for a, b in y]
    assert all(u == u.transpose() and trace(u) == 0 for u in mats)
    assert all(x * y == y * x for x, y in combinations(mats, 2))
    return mats


def choose():
    """Only a way to select integer directions. The verifier needs no eigensolver."""
    _, u = np.linalg.eigh(launch_directions()["F"])
    out = []
    for v in u.T:
        a = v * np.exp(-1j * np.angle(v[abs(v).argmax()]))
        s = 1 if np.vdot(a, R @ a).real > 0 else -1
        out.append(
            [
                s,
                *np.rint(20 * a[:10].real).astype(int).tolist(),
                *np.rint(20 * a[:10].imag).astype(int).tolist(),
            ]
        )
    return out


def constraints(rays, ms):
    rows = []
    for sign, *half in rays:
        a, b = half[:10], half[10:]
        v = fmpz_mat(
            [a + [sign * x for x in a[::-1]] + b + [sign * x for x in b[::-1]]]
        )
        vt = v.transpose()
        rows.append([(v * m * vt)[0, 0] for m in ms] + [(v * vt)[0, 0]])
    normals = fmpz_mat([v[:4] for v in rows])
    one = fmpz_mat(len(rows), 1, [1] * len(rows))
    assert normals.rank() == 4
    t = normals.transpose()
    weights = fmpq_mat(one) - normals * (t * normals).solve(t * one)
    assert min(weights.entries()) > 0 and not any((t * weights).entries())
    return rows, normals, fmpz_mat([[r[4]] for r in rows])


def vertices(rays, ms):
    rows, normal, c = constraints(rays, ms)
    seen = set()
    for active in combinations(rows, 4):
        t = fmpz_mat([r[:4] for r in active])
        if t.det() == 0:
            continue
        s = t.solve(fmpz_mat([[-r[4]] for r in active]))
        if min((normal * s + fmpq_mat(c)).entries()) < 0:
            continue
        key = tuple(s.entries())
        if key not in seen:
            seen.add(key)
            yield s


def bound(weights, ms):
    """g(p)=p*(r+r²/2+r³/3), r=1-10p. Double trace in real coordinates."""
    w, den = weights.numer_denom()
    # 20 rho=I+sum w_i M_i / den. Scale r by 2 den.
    r = den * EYE
    for n, x in zip(w.entries(), ms, strict=True):
        r -= n * x
    d = 2 * den
    q = r * r
    value = (
        6 * d**3 * trace(r)
        - 3 * d * d * trace(q)
        - d * trace((q * r))
        - 2 * trace((q * q))
    )
    margin = fmpq(value, 120 * d**4)
    if value == 0:
        assert q == d * r
        assert any(2 * r == d * (EYE + s * lift(R)) for s in (-1, 1))
    return margin


def check(rays):
    ms = basis()
    values = [bound(w, ms) for w in vertices(rays, ms)]
    assert min(values) == 0 and values.count(0) == 2
    return dict(
        vertices=len(values),
        saturating=2,
        min_positive=str(min(x for x in values if x > 0)),
    )


if __name__ == "__main__":
    # The integer rays are witnesses. Pin them across eigensolver conventions.
    rays = json.loads(OUT.read_text())["rays"] if OUT.exists() else choose()
    summary = check(rays)
    print(summary)
    OUT.write_text(
        json.dumps(
            dict(
                manifest=json.loads(INPUTS.read_text())["manifest"],
                rays=rays,
                summary=summary,
            ),
            indent=2,
        )
        + "\n"
    )
