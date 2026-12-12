"""Can locally independent records develop genuine tripartite correlations?"""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ...row_04.equal_visit import acquire
from ..bounded_drive import drive

HERE = Path(__file__).resolve().parent
PAIRS = list(combinations(range(3), 2))
BITS = np.array(list(product(range(2), repeat=3)))
PI = F(3141592653589793, 10**15)
UNIT = 10**9
HORIZON = 65536
ERROR = F(3, 100)


def graph(c, m):
    # Ground the vertex potential, then estimate the widths of moving modes.
    D = sp.Matrix(c.D)
    P = D.T * sp.Matrix(m.exact) * D / m.den
    J = sp.eye(len(P.row(0))) - P
    C = sp.Matrix(c.C)
    K = C * sp.diag(*(1 / sp.Rational(a) for a in c.area)) * C.T
    assert P * P == P and P * C == sp.zeros(105, 27) and P.trace() == 79
    B = (J / 4 + (K - K * K / 36 + P).inv() - P) / 36
    return (np.array([[F(x) for x in row] for row in A.tolist()]) for A in [P, B])


def schedule(w):
    # A proposal based only on static slopes. No free-flight scores in the choice.
    times = np.arange(1, HORIZON + 1)
    phi = np.array(w, float) * times[:, None]
    error = np.sort(np.pi - abs((phi % (2 * np.pi)) - np.pi), axis=1) - [
        0,
        np.pi,
        np.pi,
    ]
    wait = int(times[np.argmin((error**2).sum(axis=1))])
    center = 3 - sum(
        PAIRS[np.argmin(abs(((phi[wait - 1] + np.pi) % (2 * np.pi)) - np.pi))]
    )
    return wait, center


def certificate(P, B, idx, d, wait, center, r):
    S = np.array(idx)
    W = B[np.ix_(S, S)] * np.outer(d, d)
    phase = []
    for i, j in PAIRS:
        x = -P[idx[i], idx[j]] * (wait * d[i] * d[j]) / 54
        odd = int(center in (i, j))
        k = 2 * round((x / PI - odd) / 2) + odd
        assert abs(k) < 10**5
        phase.append(x - k * PI)

    def quad(x):
        return x @ W @ x

    def upper_sqrt(x):
        return F(isqrt(x.numerator * 10**24 // x.denominator) + 1, 10**12)

    total = F(0)
    for u in BITS:
        for v in BITS:
            if u[center] == v[center]:
                continue
            a, b = quad(u - v), quad(u + v)
            delta = abs(
                sum(
                    (
                        int(
                            (2 * u[i] - 1) * (2 * u[j] - 1)
                            - (2 * v[i] - 1) * (2 * v[j] - 1)
                        )
                        * z
                        / 4
                    )
                    for (i, j), z in zip(PAIRS, phase, strict=True)
                )
            )
            err = delta + upper_sqrt(a * b) + F(1, 10**8)
            total += 1 - 2 * a + 2 * a * a - F(4, 3) * a**3 - err * err / 2
    return int((total / 8 - 8 * r) * UNIT // 1)


def coded(f, idx, d, P, t, center):
    # Four signed correlations for the reference vacuum. Local linear phases removed.
    phase = np.zeros(8)
    R = f.phase**t
    for i, j in PAIRS:
        phi = -float(P[idx[i], idx[j]]) * d[i] * d[j] * t / 54
        aim = np.pi * int(center in (i, j))
        err = (phi - aim + np.pi) % (2 * np.pi) - np.pi
        phase += phi * BITS[:, i] * BITS[:, j] - 0.5 * err * (BITS[:, i] + BITS[:, j])
    alpha = (BITS * np.array(d)) @ f.write[:, idx].T
    phase += (abs(alpha) ** 2) @ R.imag
    z = (R - 1) * alpha
    H = np.exp(
        1j * (phase[:, None] - phase[None, :])
        - np.sum(abs(z[:, None, :] - z[None, :, :]) ** 2, axis=2) / 2
    )
    assert np.max(abs((z @ z.conj().T).imag)) < 1e-10
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    order = [center] + [j for j in range(3) if j != center]
    values = []
    for axes in [(X, Z, Z), (X, Y, Y), (Y, Z, Y), (Y, Y, Z)]:
        a, b, c = (axes[order.index(j)] for j in range(3))
        values.append(round(np.trace(H @ np.kron(a, np.kron(b, c))).real * UNIT / 8))
    return [int(x) for x in values]


def run(archive=False):
    data, g, c, m, prior, _ = drive.setup(archive)
    assert data["level1_manifest_sha256"] == acquire.PINS[0]
    acquire.check_operations()
    _, _, _, _, strict, sha = acquire.chart(1, archive)
    assert sha == prior["archive_sha256"]
    edges = sorted(g.edges)
    f = drive.d.launch.Field(c.C, c.area, edges, 1)
    P, B = graph(c, m)
    earlier = HERE.parent / "free_interaction/result.json"
    receipt = json.loads(earlier.read_bytes())
    assert receipt["drive_sha256"] == drive.digest(drive.HERE / "result.json")
    assert (
        receipt["manifest_sha256"] == acquire.PINS[0]
        and receipt["archive_sha256"] == sha
    )
    out = dict(
        release=data["release"],
        archive_sha256=sha,
        manifest_sha256=acquire.PINS[0],
        phase_sha256=drive.digest(earlier),
        unit=UNIT,
        horizon=HORIZON,
        error=int(ERROR * UNIT),
    )
    timing = {}

    def trial(links, d, r):
        idx = tuple(edges.index(z) for z in links)
        key = idx, tuple(map(abs, d))
        if key not in timing:
            w = [-P[idx[i], idx[j]] * abs(d[i] * d[j]) / 54 for i, j in PAIRS]
            timing[key] = schedule(w)
        t, center = timing[key]
        lower = certificate(P, B, idx, d, t, center, r)
        a, b, c, h = coded(f, idx, d, P, t, center)
        assert a - b + c + h >= lower and lower > 2950000000
        return dict(
            seams=list(idx),
            currents=d,
            wait=t,
            center=center,
            products=[a, b, c, h],
            lower=lower,
        )

    pairs = sorted(strict)
    assert pairs == [(1, 3), (10, 11), (25, 66)] and set(strict.values()) == {1}
    sources, targets = map(set, zip(*pairs, strict=True))
    assert {(a, b) for a in sources for b in targets if g.has_edge(a, b)} == set(pairs)
    out["native"] = dict(contacts=pairs, **trial(pairs, [3] * 3, F(0)))
    out["cases"] = {}
    for name in drive.CASES:
        out["cases"][name] = {}
        for route in ("launch", *drive.FORMS):
            s = prior[name]["start"] if route == "launch" else prior[name][route]["end"]
            history = receipt[name][route]
            assert s[:9] == history["decoded"]
            r = F(history["input_radius_pp12"], receipt["unit"])
            assert r < F(1, 2000)
            readings = []
            for row in data[name]["rows"]:
                q = dict(zip(s, row["q"], strict=True))
                links = []
                for i in (0, 3, 6):
                    group = s[i : i + 3]
                    (u,) = [j for j in group if q[j] != 1]
                    v = min(j for j in group if g.has_edge(u, j))
                    links.append(tuple(sorted((u, v))))
                readings.append(trial(links, [q[j] - q[i] for i, j in links], r))
            out["cases"][name][route] = dict(
                count=len(readings),
                lower=min(z["lower"] for z in readings),
                readings=readings,
            )
    out["addresses"] = {str(i): edges[i] for idx, _ in timing for i in idx}
    return json.loads(json.dumps(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    r = run(args.archive)
    dest = HERE / "result.json"
    if args.write:
        dest.write_text(json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n")
    assert r == json.loads(dest.read_text())
    print(r["native"])
    for name, forms in r["cases"].items():
        for route, item in forms.items():
            print(name, route, item["count"], item["lower"])
