"""Independent interval proof for all four-port histories from golden coordinates."""

from itertools import product
import json
from pathlib import Path
import sys
from mpmath import iv

iv.dps = 60
ROOT = Path(__file__).resolve().parent
g = (1 + iv.sqrt(5)) / 2
PORTS = {0: (0, 1, g), 1: (1, g, 0), 5: (g, 0, 1), 7: (-1, g, 0)}
EDGES = ((0, 5), (0, 7), (1, 5), (1, 7))
REG = list(product(range(3), repeat=3))
SQUARE = [(2, 0, 0), (2, 0, 1), (2, 1, 0), (2, 1, 1)]
SIGNS = [-1, 1, 1, -1]


def rotation(edge):
    u, v = [iv.matrix(PORTS[k]) for k in edge]
    c = iv.matrix(
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    )
    w = -(iv.pi / 20) * (iv.sqrt(2) * (u + v) + c)
    n = iv.sqrt(sum(a * a for a in w))
    x, y, z = w
    h = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return iv.eye(3) + h * (iv.sin(n) / n) + (h * h) * ((1 - iv.cos(n)) / n**2)


def enclose(x):
    # The stored decimal endpoints are checked against the outward interval before release.
    from decimal import Decimal, ROUND_FLOOR

    n = int(Decimal(str(float(x.mid) * 1e11)).to_integral_value(rounding=ROUND_FLOOR))
    lo = Decimal(n - 1) / Decimal(10**11)
    hi = Decimal(n + 2) / Decimal(10**11)
    assert iv.mpf(str(lo)).b <= x.a and x.b <= iv.mpf(str(hi)).a
    return [str(lo), str(hi)]


def run():
    turns = [rotation(e) for e in EDGES]
    laws = []
    bound = []
    p = []
    per = []
    for word in range(16):
        frame = {k: iv.eye(3) for k in PORTS}
        factors = []
        for j, (a, b) in enumerate(EDGES):
            x = (frame[a].T) * frame[b]
            neg = (word >> j) & 1
            factors.append(
                [
                    [(1 + (-1 if neg else 1) * x[k, m] ** 2) / 2 for m in range(3)]
                    for k in range(3)
                ]
            )
            if neg:
                frame[a], frame[b] = turns[j] * frame[a], turns[j] * frame[b]
        f, h, left, right = factors
        z = {
            (b, c): sum(left[e][b] * right[e][c] for e in range(3)) / 3
            for b, c in product(range(3), repeat=2)
        }
        joint = {(a, b, c): f[a][b] * h[a][c] * z[b, c] for a, b, c in REG}
        total = sum(joint.values())
        laws.append(joint)
        bound.append(z)
        p.append(total / 27)
        per.append(
            enclose(
                -sum(si * iv.ln(joint[t] / total) / 2 for t, si in zip(SQUARE, SIGNS))
            )
        )
    bulk = iv.mpf(0)
    exterior = iv.mpf(0)
    for w in range(16):
        marginal = p[w] / sum(p[w % 4 :: 4])
        for t, si in zip(SQUARE, SIGNS):
            pr = laws[w][t]
            bulk -= si * pr * iv.ln(pr / (27 * p[w])) / 2
            exterior += si * pr * iv.ln(bound[w][t[1:]] / marginal) / 2
    assert (bulk + exterior).a <= 0 <= (bulk + exterior).b
    return dict(
        precision=iv.dps,
        all_histories_bulk=enclose(bulk),
        all_histories_exterior=enclose(exterior),
        conditional_bulk=per,
    )


if __name__ == "__main__":
    data = run()
    file = ROOT / "intervals.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(file.read_text())
    print(
        "Verified independent outward bounds on all 16 histories and the unconditional response."
    )
