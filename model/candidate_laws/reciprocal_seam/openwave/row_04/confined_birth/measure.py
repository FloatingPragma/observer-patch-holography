"""Read the full incremental field, then a separate coherent birth on that aperture."""

from .acquire import cases, origin, HERE, FIELD, census, archive
from fractions import Fraction as Q
from math import gcd, lcm, exp, sqrt
from itertools import product
from cmath import rect
import json
import subprocess
import argparse


def frame(n, E, B):
    d = lcm(*(x.denominator for x in E + B))
    return [n, str(d), [str(int(x * d)) for x in E], [str(int(x * d)) for x in B]]


def aperture(row, p, t, w):
    a, b, k, s, ka, kb, _, _, edges = row
    m = len(edges)
    u = [kb // gcd(ka, kb), -ka // gcd(ka, kb)] + [0] * (len(p["ids"]) - 2)
    pairs = list(zip(p["left"], p["right"], strict=True))
    d = [u[i] - u[j] for i, j in pairs]
    assert d == [e[7] for e in edges] + [0] * (len(d) - m)
    N = sum(Q(c * x * x, 6) for c, x in zip(p["corners"], u, strict=True))
    assert sum(x * x for x in d) == k * N

    def turn(E):
        v = [0] * len(u)
        for x, (i, j) in zip(E, pairs, strict=True):
            v[i] += x
            if j >= 0:
                v[j] -= x
        return v

    A = [Q(x, 6) for x in p["corners"]]
    assert turn(d) == [k * x * y for x, y in zip(A, u)]
    J = [w * int(i == t) for i in range(len(d))]
    X = d[t] * w
    G = [v - x * X / (k * N) for v, x in zip(J, d)]
    shared = p["right"][t] == 1
    assert (not any(turn(G))) == shared
    if not shared:
        B = [-x / (3 * y) for x, y in zip(turn(J), A)]
        E = [v + (B[i] - (B[j] if j >= 0 else 0)) / 3 for v, (i, j) in zip(J, pairs)]
        hit = next(i for i in range(m, len(d)) if pairs[i][1] >= 0 and E[i])
        rec = dict(
            owners=[edges[t][0], edges[t][3]],
            outside=[p["taps"][hit][i] for i in [0, 3]],
            change=str(E[hit]),
        )
        return rec, [frame(0, J, []), frame(1, E, B)]
    frames = []
    x, y = Q(X), Q(0)
    for n in range(17):
        E = [g + v * x / (k * N) for g, v in zip(G, d)]
        B = [v * y / N for v in u]
        assert (x * x / k + y * y - x * y / 3) / N == X**2 / (k * N)
        assert n == 0 or all(E[i] for i in range(m) if i != t)
        frames.append(frame(n, E[:m], B[:2]))
        y -= x / 3
        x += k * y / 3
    return dict(
        u=u[:2],
        N=int(N),
        X=X,
        H=str(X**2 / (36 * k * N)),
        rim1=str(-d[0 if t else 1] * Q(X, 9) / N),
    ), frames


def interference(row, t, writes, rec):
    k = row[2]
    N = rec["N"]
    X = rec["X"]
    omega = sqrt(k * (1 - k / 36))
    R = complex(1 - k / 18, -omega / 3)
    gain = 1 / (36 * k * N * omega)
    others = [i for i in writes if i != t]
    labels = [
        sum(bit * writes[i] * row[8][i][7] for i, bit in zip(others, bits))
        for bits in product((0, 1), repeat=len(others))
    ]

    def signed(n):
        rot = R**n
        V = exp(-X * X * gain * (1 - rot.real))
        return [
            rect(
                V / len(labels),
                -n * (9 - (X + 2 * b) * X / (k * N)) / 108
                + (X + 2 * b) * X * gain * rot.imag,
            )
            for b in labels
        ]

    minimum = min(range(257), key=lambda n: abs(sum(signed(n))))
    scale = 10**10
    panels = {
        str(n): [[round(z.real * scale), round(z.imag * scale)] for z in signed(n)]
        for n in sorted({0, 1, 2, 3, 9, 16, 43, 150, minimum})
    }
    return dict(
        X_other=labels,
        unit=scale,
        contrasts=panels,
        weakest=minimum,
        blind_min_0_256=round(abs(sum(signed(minimum))), 10),
        all_wait_visibility_floor=int(exp(-2 * X * X * gain) * 10**10) / 10**10,
    )


def measure(replay=False):
    out = []
    runs = []
    for row, p, j, writes in cases():
        controls = []
        for i, w in writes.items():
            rec, frames = aperture(row, p, i, w)
            runs.append(dict(p=p, t=i, w=w, m=len(row[8]), frames=frames))
            if i == j:
                main = rec
            else:
                controls.append(rec)
        e = row[8][j]
        out.append(
            dict(
                faces=row[:2],
                owners=[e[0], e[3]],
                write=writes[j],
                archived=e[6],
                seams=len(row[8]),
                controls=controls,
                **main,
                **interference(row, j, writes, main),
            )
        )
    assert len({tuple(sorted(x["owners"])) for x in out}) == len(out) == 26
    engine = json.loads((archive.CAT / "spectrum.json").read_bytes())["engine_sha256"]
    if replay:
        assert census.digest(FIELD) == engine
        assert (
            census.digest(FIELD.with_name("electric-field.js"))
            == "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6"
        )
        subprocess.run(
            ["node", HERE / "replay.mjs", FIELD],
            input=json.dumps(runs).encode(),
            check=True,
        )
    return dict(
        release=origin.RELEASE,
        manifest_sha256=origin.MANIFEST,
        pairs_sha256=origin.PAIRS,
        engine_sha256=engine,
        register=1189,
        shared=len(out),
        written=sum(bool(x["archived"]) for x in out),
        rim_controls=len(runs) - len(out),
        records=out,
    )


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--write", action="store_true")
    args.add_argument("--collider", action="store_true")
    a = args.parse_args()
    answer = measure(a.collider)
    dest = HERE / "records.json"
    if a.write:
        dest.write_text(json.dumps(answer, indent=2) + "\n")
    assert answer == json.loads(dest.read_bytes())
    print({k: v for k, v in answer.items() if k != "records"})
