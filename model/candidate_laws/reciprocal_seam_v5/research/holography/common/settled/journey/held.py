"""A controlled current with matched yields, endpoint counts and action."""

import json

import numpy as np
from flint import acb, arb, arb_mat, ctx

from . import certify as c
from . import free as f
from . import ordered as o
from . import quantum


def rotate():
    t = (1 - 1j) / 2
    s = (1 + 1j) / 2
    return np.kron(np.eye(2), np.array([[t, s], [s, t]]))


def interval():
    with ctx.workprec(208):
        c.bounds.phase.cache_clear()
        c.bounds.block.cache_clear()
        z, selection, pos, launch = f.setup()
        B = [i for i, b in enumerate(selection & pos[:, 4]) if b]
        D = [int(z.swaps[o.EDGES.index(7)][i]) for i in B]
        ops = [c.pulse(z, layer) for layer in z.layers]
        reports = []
        for h in range(8):
            v = [acb(int(a.real)) for a in launch[:, h % 4]]
            if h >= 4:
                # AC,BD act on blank links with the positives parked.
                v = [
                    acb(1, -1) * a / 2 + acb(1, 1) * int(b.real) / 2
                    for a, b in zip(v, launch[:, (h % 4) ^ 1], strict=True)
                ]
            for op in ops + ops[:-1]:
                v = op(v)
            g = sum(abs(v[j]) ** 2 for j, s in enumerate(selection) if s)
            b = sum(abs(v[i]) ** 2 for i in B)
            d = sum(abs(v[i]) ** 2 for i in D)
            r = 2 * sum(v[i].conjugate() * v[k] for i, k in zip(B, D, strict=True))
            reports.append((g, b, d, r.real, r.imag))
        guard, left, right, X, Y = zip(*reports, strict=True)
        # Fixed normalization for the sharp group and both coherent pairs.
        A = arb_mat(
            [
                [1, 1, 1, 1, 0, 0, 0, 0],
                [0, 0, 0, 0, 1, 1, 0, 0],
                [0, 0, 0, 0, 0, 0, 1, 1],
                list(guard),
                list(left),
                list(right),
                list(X),
                [0, 1, 0, 0, 0, 0, 0, 0],
            ]
        )
        v = A.solve(arb_mat([[0]] * 7 + [[1]]))
        assert max(abs(t) for t in v.entries()) < arb("1.001")
        p = sum(guard) / 8
        slope = (arb_mat([list(Y)]) * v)[0, 0] / p
        assert arb(".3537") < slope < arb(".3538")
        n = (sum(left) + sum(right)) / (8 * p)
        z0 = (sum(left) - sum(right)) / (8 * p)
        x = sum(X) / (8 * p)
        y = sum(Y) / (8 * p)
        r = (x * x + y * y + z0 * z0).sqrt()
        entropy = -((n + r) / (n - r)).log() * y * slope / (2 * r)
        assert entropy < arb("-.002")

        # The two preparations at ±1/10 are strictly positive. N,X,Z are constant.
        def delta(factor):
            R = (x * x + z0 * z0 + (y + factor * slope) ** 2).sqrt()
            return -sum(l * l.log() for l in (1 - n, (n - R) / 2, (n + R) / 2))

        change = delta(arb(1) / 10) - delta(-arb(1) / 10)
        return {
            "direction": [c.val(t) for t in v.entries()],
            "determinant": c.val(A.det()),
            "guard": c.val(p),
            "base_N_X_Y_Z": list(map(c.val, (n, x, y, z0))),
            "current_slope": c.val(slope),
            "entropy_slope": c.val(entropy),
            "entropy_contrast": c.val(change),
            "conditional_D_contrast": c.val(slope / 10),
            "per_attempt_D_contrast": c.val(slope * p / 10),
        }


def measure():
    z, selection, pos, launch = f.setup()
    v = np.column_stack((launch, launch @ rotate()))
    ops = [f.pulse.generator(z, layer) for layer in z.layers]
    for op in ops + ops[:-1]:
        v = quantum.expm_multiply(op, v)
    # Direct detection is withheld. AB repeated once or three times before BD
    # uses the naturally vacant A in the occupied BD block.
    B = np.flatnonzero(selection & pos[:, 4])
    D = z.swaps[o.EDGES.index(7)][B]
    P, Q = v[B], v[D]
    t = (1 - 1j) / 2
    s = (1 + 1j) / 2
    out = {}
    for j, c0 in ((1, t), (3, s), (0, 1)):
        l = (abs(t * c0 * P + s * Q) ** 2).sum(axis=0)
        r = (abs(s * c0 * P + t * Q) ** 2).sum(axis=0)
        out[j] = np.array([l, r, 1 - l - r]).T
    return out


def build():
    result = interval()
    v = np.array(result["direction"])
    prob = measure()
    seed = 202612171203
    rng = np.random.default_rng(seed)
    N = 1 << 27
    trials = {}
    for tag, sgn in (("minus", -1), ("plus", 1)):
        p = 1 / 8 + sgn * v / 10
        hits = {j: rng.multinomial(N, p @ P).tolist() for j, P in prob.items()}
        trials[tag] = hits

    def difference(j):
        return np.subtract(trials["plus"][j], trials["minus"][j]) / N

    estimate = sum((difference(j)[1] - difference(j)[0]) / 2 for j in (1, 3))
    observed = difference(0)[1]
    target = result["per_attempt_D_contrast"]
    # Two differences divided by two. Each score spans length one.
    err = np.sqrt(2 * np.log(4e6) / N)
    assert (
        abs(estimate - target) < err
        and abs(observed - target) < err
        and estimate > err
        and observed > err
    )
    return {
        "manifest": f.e.s.stream.PIN,
        "certificate": result,
        "seed": seed,
        "trials_per_setting": N,
        "counts": trials,
        "predicted": estimate,
        "observed": observed,
        "joint_error": err,
    }


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
