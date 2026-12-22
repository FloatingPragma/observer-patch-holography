"""Solve the geometry-only three-invariant fiber and test both ordinary pressure forecasts."""

import argparse

from mpmath import mp, iv
import numpy as np

from native import HERE, EDGES, columns, gibbs, read, save, native_banks, digest
from ring_mesh import base_j, body, expanded, named

STAMP = "418fc5c515bc5a5ce5cb87f098d8aa164390bd7db895be73662d1146708fae1f"
NORTH = {i for e in EDGES if 0 in e for i in e if i != 0}
GROUP = [named(e, NORTH) for e in EDGES]
T = (-1 / 256, -1 / 512, 1 / 512, 1 / 256)
mp.dps = 65
iv.dps = 60


def inputs(ctx):
    return [ctx.mpf(142875) / 100000, ctx.mpf(1395) / 1000, ctx.mpf(45) / 32]


def root_and_enclosure(t):
    x = mp.matrix(inputs(mp))
    target, _ = body(mp, expanded(x, mp.mpf(0)))
    for _ in range(18):
        f, j = body(mp, expanded(x, mp.mpf(t)))
        err = mp.matrix(f) - mp.matrix(target)
        J = base_j(mp, j)
        if max(map(abs, err)) < mp.mpf("1e-54"):
            break
        x -= mp.lu_solve(J, err)
    else:
        raise ValueError("registered physical root unavailable")
    inverse = J**-1
    # 60-digit interval Newton/cubic Krawczyk inclusion, with an interval
    # for every measured invariant at the exact rational ordinary reference.
    center = [iv.mpf(mp.nstr(v, 59)) for v in x]
    B = iv.matrix(
        [[iv.mpf(mp.nstr(inverse[i, k], 58)) for k in range(3)] for i in range(3)]
    )
    radius = iv.mpf("1e-20")
    box = [v + radius * iv.mpf([-1, 1]) for v in center]
    ref, _ = body(iv, expanded(inputs(iv), iv.mpf(0)))
    val, _ = body(iv, expanded(center, iv.mpf(t)), certify=True)
    _, jbox = body(iv, expanded(box, iv.mpf(t)), certify=True)
    drift = B * (iv.matrix(val) - iv.matrix(ref))
    dev = iv.eye(3) - B * base_j(iv, jbox)
    norms = [
        abs(drift[i]) / radius + sum(abs(dev[i, k]) for k in range(3)) for i in range(3)
    ]
    contraction = max(float(v.b) for v in norms)
    assert contraction < 1 and max(
        abs(x[i] - inputs(mp)[i]) for i in range(3)
    ) < mp.mpf("0.02")
    return [mp.nstr(q, 60) for q in x], contraction


def mparams(L, edges):
    return np.array([(float(L[named(e, NORTH)]) - 45 / 32) / (9 / 32) for e in edges])


def profile():
    assert digest(HERE / "RING_DESIGN.md") == STAMP and sorted(
        GROUP.count(i) for i in range(5)
    ) == [5, 5, 5, 5, 10]
    ordinary = read("ordinary.json.gz")
    old = read("forecast.json")
    ref, faces = body(mp, expanded(inputs(mp), mp.mpf(0)), certify=True)
    base = base_j(mp, faces)
    rhs = mp.matrix([(j[2] - j[3]) * mp.mpf(9) / 640 for j in faces])
    v = -mp.lu_solve(base, rhs)
    tangent = [v[0], v[1], v[2] + mp.mpf(9) / 640, v[2] - mp.mpf(9) / 640, v[2]]
    roots = {str(t): root_and_enclosure(t) for t in T}
    rows = []
    pressure = []
    for r, cal in zip(ordinary["rows"], old["models"], strict=True):
        n = r["n"]
        edges, _, X = columns(n)
        mu0 = mparams(expanded(inputs(mp), 0), edges)
        obs = np.array(r["reported"], float)
        if n == 11:
            u = np.arange(4096)
            obs = np.bincount((u & 15) | ((u >> 5) << 4), weights=obs, minlength=2048)
        obs /= obs.sum()
        lam = np.array(cal["ordinary_inferred_weights"])
        l0, q0, z0 = gibbs(X, mu0, obs)
        p = [
            -sum(w for w, e in zip(lam, edges, strict=True) if named(e, NORTH) == i)
            / (9 / 32)
            for i in range(5)
        ]
        pressure.append(
            dict(
                n=n,
                force=p,
                derivative=sum(float(x) * y for x, y in zip(tangent, p, strict=True)),
            )
        )
        for t in T:
            x, _ = roots[str(t)]
            L = expanded(list(map(mp.mpf, x)), mp.mpf(t))
            mu = mparams(L, edges)
            tilt, q, z = gibbs(X, mu, obs)
            work = -lam @ (mu - mu0)
            delta = work + z - tilt @ mu - z0 + l0 @ mu0
            rows.append(
                dict(
                    n=n,
                    t=t,
                    lengths=[float(side) for side in L],
                    tilt=tilt.tolist(),
                    log_z=z,
                    source_work=float(work),
                    predicted_entropy=float(delta),
                )
            )
    return dict(
        design=STAMP,
        ordinary_forecast=digest(HERE / "forecast.json"),
        roots=roots,
        reference=[float(f) for f in ref],
        jacobian_determinant=float(mp.det(base)),
        group=GROUP,
        tangent=[float(v) for v in tangent],
        pressures=pressure,
        rows=rows,
    )


def complete(q, mu):
    if len(q) == 4096:
        return q
    near = sorted({i for e in EDGES if 4 in e for i in e if i != 4})
    visible = [i for i in range(12) if i != 4]
    u = np.arange(2048)[:, None]
    X = 1 - 2 * ((u >> np.array([visible.index(i) for i in near])) & 1)
    m = np.array([mu[EDGES.index(tuple(sorted((4, j))))] for j in near])
    w = np.linalg.solve(X.T @ (q[:, None] * X), m)
    c = X @ w
    assert np.max(abs(c)) < 1
    v = np.arange(4096)
    z = (v & 15) | ((v >> 5) << 4)
    return q[z] * (1 + (1 - 2 * ((v >> 4) & 1)) * c[z]) / 2


def acquire():
    f = read("ring_forecast.json")
    rng = np.random.default_rng(261207)
    native = native_banks()[1]
    reporter = read("ordinary.json.gz")["reporter"]
    mats = {n: columns(n) for n in (11, 12)}
    out = []
    size = 2**48
    for case in f["rows"]:
        n = case["n"]
        edges, _m, X = mats[n]
        L = case["lengths"]
        mu = mparams(L, EDGES)
        weights, q, logZ = gibbs(X, mparams(L, edges))
        p = complete(q, mu)
        src = rng.multinomial(2**50, p)
        reported = np.zeros(4096, dtype=np.int64)
        wrong = 0
        for i, k in enumerate(src):
            error = rng.binomial(k, reporter["errors"][(i >> 4) & 1])
            wrong += int(error)
            reported[i] += int(k - error)
            reported[i ^ 16] += int(error)
        u = np.arange(4096)
        banks = []
        for i, j in EDGES:
            pi = np.bincount(
                2 * ((u >> i) & 1) + ((u >> j) & 1), weights=p, minlength=4
            )
            pair = rng.multinomial(size, pi)
            words = [
                rng.multinomial(size, native[same]).tolist() for same in (False, True)
            ]
            ticks = rng.binomial(size, 0.5, 2)
            banks.append(dict(pair=pair.tolist(), signs=words, ticks=ticks.tolist()))
        out.append(
            dict(
                n=n,
                t=case["t"],
                weights=weights.tolist(),
                logZ=logZ,
                reported=reported.tolist(),
                wrong=wrong,
                banks=banks,
            )
        )
    return dict(
        forecast=digest(HERE / "ring_forecast.json"),
        seed=261207,
        offers=size,
        word_trials=2**50,
        rows=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("forecast", "held"))
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    run, name = (
        (profile, "ring_forecast.json")
        if args.stage == "forecast"
        else (acquire, "ring_held.json.gz")
    )
    result = run()
    save(name, result, args.write)
    if args.stage == "forecast":
        print(
            "geometry",
            result["jacobian_determinant"],
            "pressures",
            result["pressures"],
            "roots",
            result["roots"],
        )
    print(args.stage, len(result["rows"]), digest(HERE / name))
