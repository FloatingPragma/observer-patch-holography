"""Certify receiver line weights without any launch amplitudes."""

from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
import json
import sympy as sp

from . import minors
from .. import listen
from ....row_29.forced_step.forced_step import archive, sphere_chart

ELECTRIC = "51e299602c480acfa15326444e2b8c3bb5eda1a517088ad8f37460961f5fde08"
UNIT = 10**12
TOL = Q(1, 10**7)


def require(test, msg):
    if not test:
        raise ValueError(msg)


def evaluate(poly, lo, hi):
    # Rational Horner interval at a nonnegative argument.
    x = y = Q(0)
    for k in poly.all_coeffs():
        x, y = min(x * lo, x * hi) + Q(k), max(y * lo, y * hi) + Q(k)
    return x, y


def weights():
    """Local spectral measure from residues of a rank-one determinant ratio."""
    chart = sphere_chart("level1", "c2", *archive(1))
    C = sp.zeros(len(chart.seams), chart.faces)
    for j, col in enumerate(chart.curl):
        for i, sign in col.items():
            C[i, j] = sign
    require(C.shape == (105, 27) and chart.seams[82] == (52, 56), "receiver")
    A = sp.diag(*[sp.Rational(x) for x in chart.areas])
    v = C[82, :].T
    H = C.T * C
    P = sp.Poly((A.inv() * H).charpoly().as_expr())
    N = sp.Poly((A.inv() * (H - v * v.T)).charpoly().as_expr())
    roots = P.intervals(eps=sp.Rational(1, 10**46))
    require(len(roots) == 27 and roots[0] == ((0, 0), 1), "incomplete spectrum")
    bounds = []
    grid = 10**25
    for (x, y), mult in roots[1:]:
        lo, hi = Q(x), Q(y)
        require(mult == 1 and 0 < lo <= hi < 9, "gain order")
        low, high = evaluate(N, lo, hi)
        u, w = evaluate(P.diff(), lo, hi)
        require(u * w > 0, "slope crosses zero")
        vals = [z / s for z in (low, high) for s in (u, w)]
        p = isqrt(lo * (1 - lo / 36) * grid**2 // 1)
        q = isqrt(hi * (1 - hi / 36) * grid**2 // 1) + 1
        require(min(vals) > 0 and p > 0, "invisible line")
        bounds.append((min(vals) * grid / q, max(vals) * grid / p))
    a = [x * grid // 1 for x, _ in bounds]
    b = [-(-x * grid // 1) for _, x in bounds]
    s = [x * UNIT // sum(b) for x in a]
    require(
        all(y * UNIT <= (z + 1) * sum(a) for y, z in zip(b, s, strict=True)),
        "resolution",
    )
    return s


def validate(table, raw):
    require(
        len(table) == 26 and min(table) > 0 and sum(table) <= UNIT <= sum(table) + 26,
        "intensity",
    )
    D = sp.Matrix(
        [
            [
                sp.Rational(x, minors.UNIT) + sp.I * sp.Rational(y, minors.UNIT)
                for x, y in row
            ]
            for row in raw
        ]
    )

    def brackets(G, x):
        return sp.expand((G - x * sp.eye(2)).det())

    defect = (sp.eye(2) - D * D.adjoint()).expand()
    require(defect[0, 0] > 0 and brackets(defect, 0) > 0, "contraction")
    gram = (D * sp.diag(*[sp.Rational(t, UNIT) for t in table]) * D.adjoint()).expand()
    for lo, hi in (minors.A, minors.B):
        require(brackets(gram, lo + TOL) * brackets(gram, hi - TOL) < 0, "aperture")
    return minors.certify(raw)


def derive():
    raw = listen.SOURCE.read_bytes()
    require(sha256(raw).hexdigest() == ELECTRIC, "wrong electric bank")
    data = json.loads(raw)
    require(
        data["inputs"]["listener"] == [52, 56] and data["unit"] == minors.UNIT,
        "detector",
    )
    checked = dict(source_sha256=ELECTRIC, **listen.decode(data))
    require(checked == json.loads(listen.OUT.read_bytes()), "detector mismatch")
    bank = checked["measurements"]["compensated"]
    lower = Q(13654, 10**6)
    upper = Q(19096, 10**6)
    require(
        Q(str(bank["lower"])) > lower and 0 < Q(str(bank["trace_upper"])) <= upper,
        "moment margins",
    )
    table = weights()
    proof = validate(table, data["prediction"])
    beta = Q(proof["beta"])
    a, b = max(minors.A), min(minors.B)
    tau = Q(572, 1000)
    require(a / (a + b) < tau, "higher occupations")
    alpha = 1 - Q(proof["gamma"])
    eta = alpha * (1 + tau) - 1
    require(0 < eta < lower / upper <= 2 * alpha - 1, "one-quantum contribution")
    s = (lower - eta * upper) / (2 * alpha - 1 - eta)
    require(
        s / a > Q(1658, 10000)
        and (1 + lower / upper) / (2 * alpha) > Q(9452, 10000)
        and lower / beta > Q(2260, 10000),
        "rounded guarantees",
    )
    cap = Q(2866, 100000)
    for x in minors.A:
        for y in minors.B:
            require(
                (cap + alpha * tau * x) * (cap + alpha * tau * y) > alpha**2 * x * y,
                "single cap",
            )
    require((lower - eta * upper) / cap > Q(1924, 10000), "single margin")
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        electric_sha256=ELECTRIC,
        owners=[52, 56],
        level=data["level"],
        weights_floor=table,
        unit=UNIT,
        allowed_intensity_error=str(TOL),
        witness_lower=bank["lower"],
        trace_upper=bank["trace_upper"],
        matrix=proof,
        multi_cap=str(eta),
        nonempty_floor=0.226,
        single_cap=str(cap),
        one_in_pair_floor=0.1924,
        filter_success_floor=0.1658,
        bell_overlap_floor=0.9452,
        condition="Per compensated source success. The additional coherent mode filter is a predicted operation. Occupations outside the two modes are unrestricted.",
    )


if __name__ == "__main__":
    print(json.dumps(derive(), indent=2, ensure_ascii=False))
