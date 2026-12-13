"""A single powered rim, with and without an outside commuting voltage."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from sympy import Matrix, Poly, Symbol

from ..modular import read as one

HERE = Path(__file__).resolve().parent
SCALE = 10**10
E_LO = (0, 6944115506, -540838920, 21398927)
E_HI = (4129727671, 6735579770, -761801274, 45320707)
B_LO = (0, 9168080930, -1701838317, 175500293, -7179158)
B_HI = (4204449499, 6610039243, -1045380775, 94330266, -3265262)


def certify():
    x = Symbol("x")

    def positive(p):
        # Remove the permitted equality at the zero endpoint.
        while p.subs(x, 0) == 0:
            p = Poly(p, x).exquo(Poly(x, x)).as_expr()
        assert p.subs(x, 0) > 0 and Poly(p, x).count_roots(0, 12) == 0

    for i, c in enumerate((E_LO, E_HI, B_LO, B_HI)):
        p = sum(Q(a, SCALE) * x**j for j, a in enumerate(c))
        positive(p)
        q = (36 - x) * p**2 - 36 * x if i < 2 else 36 * p**2 - x * (36 - x)
        positive(q if i % 2 else -q)


def envelope():
    certify()
    p, C, A = one.pump.chart()
    e = C[:, 0]
    # Take a disjoint external contact, oriented from face 2 toward face 3.
    j = next(
        i for i, t in enumerate(p["taps"]) if t[0] == 1360241243 and t[3] == 1360241240
    )
    z = 6 * Matrix([v * C[i, 3] ** 2 for i, v in enumerate(e)]) - e
    assert z.dot(e) == 0 and z.dot(C[:, 1]) == 0
    assert C.T * z == 5 * C[j, 2] * C.row(j).T and abs(C[j, 2]) == 1
    assert C[j, 0] == C[j, 1] == 0
    # Check the individual-rim control and that the extra reader is disjoint.
    ends = {p["taps"][j][0], p["taps"][j][3]}
    rim = [i for i, x in enumerate(e) if x]
    assert len(rim) == 6 and sum(bool(C[i, 3]) for i in rim) == 1
    for i in rim:
        a, b = p["taps"][i][0], p["taps"][i][3]
        assert ends.isdisjoint({a, b})
        assert (
            C[i, 0] * C.row(i)
            == (C.T * e + (1 if C[i, 3] else Q(-1, 5)) * C.T * z).T / 6
        )
    # Verify all three local face columns used in the two Krylov steps
    # have only known neighbours and are fully covered by the receipt.
    inside = [0, 2, 3]
    L = A.inv() * C.T * C
    R = Matrix.hstack(e, z)
    assert all(not any((C.T * R).row(k)) for k in range(C.cols) if k not in inside)
    for k in inside:
        assert all(
            min(a, b) >= 0
            for a, b in zip(p["left"], p["right"], strict=True)
            if k in (a, b)
        )
    KR = C * A.inv() * (C.T * R)
    h = C.T * KR
    electric = [R.T * R, R.T * KR, KR.T * KR, h.T * A.inv() * h]
    # These face moments only need columns touching 0 and its neighbours.
    magnetic = [(L**j)[0, 0] for j in range(5)]

    def calc(c):
        return (
            sum((a * M for a, M in zip(c, electric, strict=True)), Matrix.zeros(2))
            / SCALE
        )

    lo, hi = calc(E_LO), calc(E_HI)

    def mag(c):
        return Q(sum(a * m for a, m in zip(c, magnetic, strict=True)) / SCALE)

    t, T = mag(B_LO), mag(B_HI)
    u = Q(lo.det() / lo[1, 1])
    U = Q(hi[0, 0])
    # Evaluate lower and upper cross covariance from the Loewner interval.
    half = (hi - lo) / 2
    center = (hi + lo)[0, 1] / 2
    assert center > Q(3, 10) and (center - Q(3, 10)) ** 2 > half[0, 0] * half[1, 1]
    assert 0 < lo[1, 1] <= hi[1, 1] < Q(45, 2)
    assert Q(3, 10) ** 2 / Q(45, 2) == Q(1, 250)
    assert Q(165, 10) < u < U < Q(1677, 100)
    assert Q(2186, 1000) < t < T < Q(2205, 1000)
    return dict(
        rim=p["ids"][0],
        outside=p["taps"][j][:4],
        orientation=int(C[j, 2]),
        magnetic_moments=list(map(str, magnetic)),
        electric_moments=[list(map(str, m)) for m in electric],
        electric_lo=list(map(str, lo)),
        electric_hi=list(map(str, hi)),
        magnetic_bounds=[str(t), str(T)],
        conditioned_lower=str(u),
    )


def bounds():
    low, high = Q("1.00095"), Q("1.0135")
    u, U, t, T = map(Q, ("16.50", "16.77", "2.186", "2.205"))
    assert low**2 < u * t / 36 and U * T / 36 < high**2
    e5 = sum(Q(5**j, factorial(j)) for j in range(30))
    assert e5 + Q(5**30, factorial(30)) / (1 - Q(5, 31)) < (high + 1) / (high - 1)
    assert sum(Q("7.7") ** j / factorial(j) for j in range(30)) > (low + 1) / (low - 1)
    w, W = Q("2.236"), Q("2.237")
    assert w**2 < 5 < W**2 and 322 < 722 / W < 722 / w < 323
    assert 5 * (36 / W / U + w / T) / 4 > Q("2.46")
    assert Q("7.7") * high * (36 / w / u + W / t) / 4 < Q("3.91")
    assert (36 / W) / (250 * U**2) > Q(1, 5000)
    assert 322 * Q(1, 4000) > Q("0.0804")
    # Equal work, different phase on two launch tickets.
    assert 5 * 38**2 * (5 / T - 36 / u) / 36 > 17
    # Displaced thermal number tail via its generating function at 2.
    assert high * 323 * max(36 / w / u, W / t) / 2 < 168
    assert (high - 1) / 2 < Q("0.007")
    assert 168 / Q("0.993") < 170
    assert sum(Q(1, factorial(j)) for j in range(5)) + Q(1, 100) < Q(11, 4)
    assert Q(11, 4) ** 2 < 8 and Q(11, 4) ** 170 / Q("0.993") < 2**256
    assert 2 * 9 * Q(2**256, 2**510) < Q(1, 2**240)
    return dict(
        nu=[str(low), str(high)],
        beta=["5", "7.7"],
        score_in_units_of_K=["2.46", "3.91"],
        outside_increase_nats_above="0.08",
        edge_slope="0",
        equal_work_launch_gap_nats_above=17,
        number_bits=9,
        clipping_error_below_nats="2^-240",
    )


def run(full=False):
    raw = (one.HERE / "readings.json").read_bytes()
    doc = json.loads(raw)
    assert doc == one.run(full)
    for p, y, _ in doc["source"]["signed_centres"]:
        # The one-rim displacement in X, Y is (P+Y)/2 and
        # Y/2-(P+Y)/12 in terms of the full difference coordinates.
        x = Q(p + y, 12)
        assert 5 * x * x + (Q(y, 2) - x) ** 2 == 18 * one.W
    return dict(
        release=doc["release"],
        run=doc["run"],
        manifest_sha256=doc["manifest_sha256"],
        modular_sha256=sha256(raw).hexdigest(),
        measured=envelope(),
        bounds=bounds(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    opts = parser.parse_args()
    data = run(opts.full)
    if opts.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified the restricted number score and the central control.")
    else:
        print(json.dumps(data, indent=2))
