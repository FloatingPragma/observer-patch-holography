"""Several launches before a common wave. Two further forecasts and a fourth receiver."""

import argparse
import json
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sy
from flint import nmod_mat

from . import rail_extension as ex
from .rail_rays import modular


def prior():
    cap, full = ex.prior()
    r = ex.read("rail_extension")
    full.extend(ex.decode(r["returns"][str(i)]["table"]) for i in (10, 11))
    return cap, full


def forecast():
    return ex.next_two(*prior())


LOCK = "09eb0848aeba85e88f430398ae2fe70e1b517eb0a39682b24770be1eb43fa7c8"
TAPS = "PQRW"


def extend(mount):
    cap, K = prior()
    prediction, lock = forecast()
    assert lock == LOCK
    old = {i: r for i, *r in ex.read("rail_extension")["registration"]}
    if mount:
        index = ex.archive()
    else:
        index = old | {i: r for i, *r in ex.read("rail_trains")["extra_rows"]}
    g, edges, sizes = ex.region(cap, index)
    for i in range(len(g.area)):
        for a, b in g.boundary[i]:
            g.face(b, a)
    sizes.append(len(g.area))
    assert all(index[i] == v for i, v in old.items())
    obs = ex.direct(g, edges, 13)
    assert obs[:12] == K
    returns = {}
    for n in (12, 13):
        r = prediction[str(n)]
        M = ex.decode(r["centre"])
        V = K[1] * sy.Rational(r["width_per_first"])
        Z = obs[n]
        assert Z == Z.T
        for i in range(14):
            for j in range(14):
                assert (
                    M[i, j] * Z[i, j] > 0
                    and (Z[i, j] - M[i, j]) ** 2 <= V[i, i] * V[j, j]
                )
        returns[str(n)] = {
            "table": ex.encode(Z),
            "max_radius": r["max_radius"],
            "fixed_signs": r["signs_fixed"],
            "max_error": str(max(map(abs, Z - M))),
        }
    return obs, {
        "source": cap["source"],
        "inputs": {f: ex.digest(ex.HERE / f) for f in (*ex.OLD, "rail_extension.json")},
        "forecast_digest": lock,
        "face_counts": sizes,
        "extra_rows": [[i, *index[i]] for i in sorted(set(index) - set(old))],
        "returns": returns,
    }


def blocks(K, m, taps):
    """Pulse j contributes K_{n-j} to visit n. Launches j=0,...,m-1."""
    idx = list(ex.ACTIVE)
    return [
        sy.Matrix.vstack(
            *(
                sy.Matrix.hstack(*(K[n - j][i, idx] for j in range(m)))
                for n in range(m, m + 10)
            )
        )
        for i in taps
    ]


def stack(parts, p):
    return nmod_mat([r for y in parts for r in y.tolist()], p)


def test_gain(A, m, p):
    # Left nullspace of the tall full column rank launch matrix.
    Z, S = stack(A, p).transpose().nullspace()
    assert S == 10 + m
    L = np.asarray(
        [[int(t) for t in row[:S]] for row in Z.tolist()], dtype=np.int64
    ).T.reshape(S, m + 1, 10)
    ix = np.array(list(combinations(range(S), 10)))
    grid = np.array(
        [
            np.bincount(a, minlength=m + 1)
            for a in combinations_with_replacement(range(m + 1), 10)
        ]
    )
    # Each row is the list of all degree ten minors at one gain vector.
    table = []
    for g in grid:
        X = (g @ L) % p
        table.append([int(nmod_mat(data, p).det()) for data in X[ix].tolist()])
    assert len(grid) == len(ix)
    return len(ix), int(nmod_mat(table, p).det())


def certificate(K, taps, p=1009):
    m = len(taps) - 1
    blocks10 = blocks(K, m, taps)
    A = [nmod_mat(modular(x, p), p) for x in blocks10]
    B = [nmod_mat(modular(x[:9, :], p), p) for x in blocks10]
    U = stack(B[:m], p)
    T = B[m] * U.inv() * stack([nmod_mat(modular(sy.eye(9), p), p)] * m, p)
    count, det = test_gain(A, m, p)
    assert int(T.det()) and det
    return {
        "nine_date_input_det": int(U.det()),
        "last_receiver_on_equal_histories_det": int(T.det()),
        "ten_date_minors": count,
        "ten_date_evaluation_det": det,
        "prime": p,
    }


def illustrate(K):
    """Set four independent histories from the same response library. Test a fresh receiver."""
    from .rail_parallax import compare, incoming, s

    f = sy.Poly((1 - s**2) ** 4, s)

    def rows(r, h):
        def values(t):
            jet = [f.diff((s, j)).eval(sy.Rational(t, 5)) / 5**j for j in range(3)]
            return incoming(jet, sy.Rational(1, r), h)

        return sy.Matrix([values(t) for t in range(-4, 6)])

    P, Q, R, W, B = blocks(K, 4, (10, 11, 12, 13, 7))
    A = sy.Matrix.vstack(P[:9, :], Q[:9, :], R[:9, :], W[:9, :])
    U = A.inv(method="DM")
    assert A * U == sy.eye(36)
    idx = [1, 4, 6]
    book = {}
    for model, h, rr in [
        ("I", sy.S.Zero, [6, 7, 8, 9]),
        ("II", sy.Rational(1, 144), [9, 8, 7, 6]),
    ]:
        goal = sy.Matrix.vstack(*(rows(r, h)[:9, :] for r in rr))
        x = U * goal
        assert A * x == goal
        traces = [a * x for a in (P, Q, R, W, B)]
        ratios = []
        for z in traces[1:4]:
            ratio, T = compare(traces[0][idx, :], z[idx, :])
            assert traces[0][:9, :] * T == z[:9, :]
            ratios.append(str(ratio))
        assert ratios == [str(sy.Rational(r, rr[0])) for r in rr[1:]]
        # The monopole template is even and zero at the next mark.
        u, v = traces[4][0, 0], traces[4][8, 0]
        outside = [t[9, 0] for t in traces[:4]]
        assert u != v and all(outside)
        book[model] = {
            "radii_requested": rr,
            "ratios_read": ratios,
            "additional_fitted_rows_per_station": 6,
            "max_absolute_coefficient": float(max(map(abs, x))),
            "BK_endpoint_difference_abs": float(abs(u - v)),
            "half_BK_endpoint_difference": float(abs(u - v) / 2),
            "next_monopole_at_four_contacts": list(map(float, outside)),
        }
    return book


def make(mount=False):
    K, r = extend(mount)
    r["scope"] = (
        "2a. Held sharp AD material. Measured pulse library on the signed cut and linear combinations on separate copies. Consecutive launches before the first comparison. Common visit labels after the final launch. No clock or chart inferred from the adjusted controls."
    )
    cert = {}
    for m in (1, 2, 3):
        for choice in combinations(range(10, 14), m + 1):
            cert["".join(TAPS[i - 10] for i in choice)] = certificate(K, choice)
    cert["PQRW-BK"] = certificate(K, (10, 11, 12, 13, 7))
    r["trains"] = cert
    r["tailored"] = illustrate(K)
    return r


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
