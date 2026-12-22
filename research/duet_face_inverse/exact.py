"""Two integer calculations of the orientation, plus local sensitivity."""
import json
from math import comb, lcm

from flint import fmpz_mat
import numpy as np

from model.candidate_laws.chime.sphere import sphere
from model.candidate_laws.duet.experiments.duet_cycle.face import certify, execute, recover
from .design import A, B, CORE, DRAWS, LATE, STOPS, check

L = 30000
I = np.eye(20, dtype=int).astype(object)
K = A.astype(object) - 3 * I
HIGH = {8, 9, 10, 11, 13, 17, 19}


def geometry(graph=A, stops=STOPS):
    triangles = list(map(set, sphere(0)))
    shared = [[int(len(f & g) == 2) for g in triangles] for f in triangles]
    sim = execute.Cycle(np.ones(20, int))
    pairs = sorted(tuple(sorted(e)) for e in sim.mesh.pair.tolist())
    edges = [(i, j) for i in range(20) for j in range(i) if shared[i][j]]
    check(np.array_equal(graph, shared) and (graph.sum(1) == 3).all()
          and pairs == sorted((j, i) for i, j in edges) and len(edges) == 30
          and tuple(sim.face_homes[0]) == tuple(range(5)), "labelled graph")
    layers = [s.tolist() for s in recover.layers()]
    check(layers == [list(range(i, i + 5)) for i in (0, 5, 15, 10)], "layers")
    check(set(CORE) <= set(stops) and tuple(execute.SIZES) == CORE, "missing core")
    crossing, paths = [], []
    for r, (u, v) in enumerate(zip(layers, layers[1:]), 1):
        m = graph[np.ix_(u, v)]
        p = np.linalg.matrix_power(graph, r)[:5, v]
        for matrix, d in ((m, 2 if r == 2 else 1), (p, min(r, 2))):
            check((matrix <= 1).all() and (matrix.sum(0) == d).all()
                  and (matrix.sum(1) == d).all()
                  and abs(int(fmpz_mat(matrix.tolist()).det())) == d, "path counts")
        crossing.append(m.tolist())
        paths.append(p.tolist())
    bounds = [certify.enclose(i) for i in range(5)]
    for row in bounds:
        for (lo, hi), s in zip(row, (1, -1, -1, 1), strict=True):
            check(min(lo*s, hi*s) > 0, "core signs")
    return dict(edges=pairs, layers=layers, crossing=crossing, paths=paths,
                bounds=[[[str(a), str(b)] for a, b in row] for row in bounds])


def differentiated(t, stops):
    """Propagate a unit impulse and its 20 derivative columns per listener."""
    c = L*I + K*t
    rows = {}
    for h in range(5):
        old = I[:, h]
        v = c[:, h]
        before = 0*I
        grad = K*old
        for n in range(1, max(stops)+1):
            if n in stops:
                rows[n, h] = (v[h], grad[h].tolist())
            before, grad = grad, 2*(c @ grad + K*v) - L**2*before
            old, v = v, 2*(c @ v) - L**2*old
    a, j = zip(*(rows[key] for key in sorted(rows)))
    check(all(type(z) is int for z in [*a, *sum(j, [])]), "integer arithmetic")
    return list(a), list(j)


def bareiss(matrix):
    m = [row.copy() for row in matrix]
    sign = prev = 1
    for i in range(len(m)-1):
        k = next(k for k in range(i, len(m)) if m[k][i])
        if i != k:
            m[i], m[k] = m[k], m[i]
            sign *= -1
        for row in m[i+1:]:
            for j in range(i+1, len(m)):
                row[j], rem = divmod(m[i][i]*row[j] - row[i]*m[i][j], prev)
                check(rem == 0, "nonintegral elimination")
        prev = m[i][i]
    return sign*m[-1][-1]


def interpolated(t):
    """Forward Newton differences of squared diagonal entries, row evolution."""
    def sample(y):
        c = fmpz_mat([[L*int(i == j) + (int(A[i,j])-3*int(i == j))*y[j]
                       for j in range(20)] for i in range(20)])
        prev = fmpz_mat(I[:5].tolist())
        cur = prev*c
        out = []
        for n in range(1, 12):
            if n in LATE:
                out.extend(int(cur[i, i])**2 for i in range(5))
            prev, cur = cur, 2*cur*c - L**2*prev
        return out

    scale = lcm(*range(1, 23))
    origin = sample(t)
    cols = []
    for j in range(20):
        col = [0]*20
        # Derivative at zero of the Lagrange basis on 0,...,22.
        for k in range(1, 23):
            y = t.copy()
            y[j] += k
            w = (-1)**(k+1)*comb(22, k)*(scale//k)
            for i, z in enumerate(sample(y)):
                col[i] += w*(z-origin[i])
        check(all(z % scale == 0 for z in col), "interpolation")
        cols.append([z//scale for z in col])
    return fmpz_mat(cols).transpose()


def witness(t, expected):
    a, jac = differentiated(t, LATE)
    sq = [[2*v*b for b in row] for v, row in zip(a, jac, strict=True)]
    verify_squared(t, sq)
    da, df = map(bareiss, (jac, sq))
    check(da < 0 and expected*df > 0 and int(fmpz_mat(sq).det()) == df, "orientation")
    return dict(t=t, U=a, gradient=jac, det_U=str(da), det_U_squared=str(df),
                sign_U=-1, sign_squared=expected, home0_at10=a[10]/L**10)


def verify_squared(t, sq):
    check(interpolated(t) == fmpz_mat(sq), "squared rows or ordering")


def symmetric(x, stops):
    p = np.sqrt(x)
    d = np.eye(20) + p[:, None]*B*p
    # Direct power expansion, independent of the differentiated recurrence.
    def poly(n):
        co = np.polynomial.Chebyshev.basis(n).convert(kind=np.polynomial.Polynomial).coef
        return sum(c*np.linalg.matrix_power(d, k) for k, c in enumerate(co))
    return np.concatenate([poly(n).diagonal()[:5] for n in stops])


def sensitivity(t, stops):
    x = np.array(t)/10000
    a, j = differentiated(t, stops)
    scales = np.repeat([float(L**n) for n in stops], 5)
    a = np.array(a, float)/scales
    j = np.array(j, float)*10000/scales[:, None]
    direct = np.array([symmetric(x+1e-20j*e, stops).imag/1e-20 for e in np.eye(20)]).T
    np.testing.assert_allclose(symmetric(x, stops), a, atol=2e-12, rtol=0)
    np.testing.assert_allclose(direct, j, atol=2e-11, rtol=0)
    check(np.all((abs(a) > 0) & (abs(a) < 1)), "irregular information")
    return j*(2*np.sign(a)/np.sqrt(1-a*a))[:, None]


def local():
    old = tuple(execute.SIZES.values())
    parts = [divmod(n*sum(DRAWS), sum(old)) for n in old]
    ranked = sorted(range(4), key=lambda k: -parts[k][1])
    add = ranked[:sum(DRAWS)-sum(q for q, _ in parts)]
    scaled = tuple(q+int(k in add) for k, (q, _) in enumerate(parts))
    result = {}
    for name, stops, weights in (("historical", CORE, old), ("late", LATE, None),
                                 ("hybrid", STOPS, DRAWS), ("ablation", CORE, scaled)):
        j = sensitivity([9240]*20, stops)
        sensitivity([8990+25*i for i in range(20)], stops)
        def sigma(w):
            m = np.repeat(np.sqrt(w), 5)[:, None]*j
            return float(np.linalg.svd(m, compute_uv=False)[-1])
        one = np.ones(len(stops))
        row = dict(stops=stops, equal_total=sigma(one/len(stops)), per_setting=sigma(one))
        if weights:
            row.update(draws=weights, allocated=sigma(weights),
                       settings=15*len(stops), launches=15*sum(weights),
                       exchanges=15*sum(a*b for a,b in zip(stops, weights, strict=True)))
        result[name] = row
    return result


if __name__ == "__main__":
    points = [[9240]*20, [9539 if i in HIGH else 8941 for i in range(20)]]
    print(json.dumps(dict(geometry=geometry(), local=local(),
                          witnesses=[witness(t, s) for t,s in zip(points, (1,-1))])))
