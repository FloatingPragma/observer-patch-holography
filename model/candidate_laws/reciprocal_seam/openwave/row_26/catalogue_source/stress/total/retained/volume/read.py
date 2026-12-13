"""A volume adjustment on three measured combinations, with a held reader."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from sympy import Matrix, eye, zeros

from .. import read as held
from ..resolution import read as pair
from ....joint import read as joint

HERE = Path(__file__).resolve().parent
W = pair.W
K = Q(1032, 17) * W
EPS = Q(1, 1024)
# Input order is joint.OUT. Both transformations retain the same total Z.
X = Matrix([[1, 0, 0, 0, 0, 0], [0, 1, 1, 1, 0, 0], [0, 0, 0, 0, 1, 1]])
X[1, :] /= 3
X[2, :] /= 2
ALT = Matrix([[1, 1, -2, 1, 1, -1], [0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 0, 1]])
Z = Matrix([[1, 3, 2]])


def centres():
    patch, edges = joint.setup()
    book, _ = joint.field(edges)
    rows = Matrix(
        [book[tuple(sorted(i - joint.base for i in c))] for c in held.r.MATCHED]
    ).T
    _, d = held.gradients()
    delta = 3 * pair.restricted(d, edges) / 2
    assert list(204 * rows[6, :]) == [-331, -306, -281]
    assert Z * X == Z * ALT == Matrix([[1] * 6])
    x, alt = [m * rows[:6, :] for m in (X, ALT)]
    u = X * delta
    assert u == ALT * delta == Matrix([-25, -29, -30]) / 136
    assert 204 * x.T == Matrix([[43, 107, 174], [-102, 102, 204], [-43, 97, 132]])
    assert 204 * (alt - x) == Matrix([[0, 0, -204], [0, 0, 0], [0, 0, 102]])
    p, q = Matrix([-1, 0, 1]), Matrix([1, -2, 1])
    assert alt * p == x * (p - q) and alt * q == zeros(3, 1)
    assert rows[6, :].dot(p) / 12 == W and rows[6, :].dot(q) == 0
    assert (Z * x * p)[0] * (Z * u)[0] == K and (Z * x * q)[0] == 0
    # The two readers see identical transverse modes. This includes every
    # propagated moving increment. The stationary dipole was checked above.
    incidence = Matrix(
        [
            [int(left == j) - int(right == j) for j in range(len(patch["ids"]))]
            for left, right in zip(patch["left"], patch["right"], strict=True)
        ]
    )
    assert (X - ALT) * incidence[list(joint.OUT), :] == zeros(3, incidence.cols)
    return patch, x, alt, u, (x * p, x * q, alt * p)


def limits(patch, x, alt, u, vectors):
    mm = joint.moments(patch)
    block, _ = joint.interval(mm)
    # G >= 2 sqrt(3) M1 > 1.4 I by the leading principal minors.
    low = Q(7, 5)
    B = Q(346, 100) * mm[1] - low * eye(3)
    assert Q(346, 100) ** 2 < 12 and all(B[:i, :i].det() > 0 for i in (1, 2, 3))
    # The projected moving fields obey the same contraction for either reader.
    a, b, c = Q(7, 4), Q(22, 5), Q(41, 4)
    assert all(m.col(i).dot(m.col(i)) < a * a for m in (x, alt) for i in range(3))
    assert u.dot(u) < Q(36, 100) ** 2
    assert (b - a - Q(72, 100)) ** 2 > Q(4, 3) * 9 * Q(59, 204)
    assert (c - a) ** 2 > Q(4, 3) * 54
    noise = EPS * (548 * a * a + 204 * b * b + 64 * c * c) / 816
    assert noise < Q(15, 1000)
    s0, s1 = joint.bounds(mm, Z.T)
    assert 71 < s0 < s1 + 14 * noise < 73
    assert K * EPS / (10 * 73) > Q(165, 10**8)
    assert Q(1, 1250) + K * 14 * noise / s0**2 < K / (20 * (s1 + 14 * noise))

    def slope(v, lo, hi):
        # Bound the affine numerator and positive determinant separately.
        i, j, k = joint.T * v
        r, s, t = joint.T * u
        nd = [
            (Q(j * s * C + k * t * A - (j * t + k * s) * B), A * C - B * B)
            for A, B, C in product(block["a"], block["b"], block["c"])
        ]
        num, den = zip(*nd, strict=True)
        assert min(den) * min(block["h"]) / 4 > 68
        vals = [Q(i * r) / h + n / d for h, n, d in product(block["h"], num, den)]
        perturb = joint.sqrt_bounds(v.dot(v) * u.dot(u))[1] * noise / low**2
        assert lo < min(vals) - perturb and max(vals) + perturb < hi
        return [str(lo), str(hi)]

    bounds = [
        slope(v, Q(i, 1000), Q(j, 1000))
        for v, (i, j) in zip(vectors, [(11, 16), (33, 42), (-31, -18)], strict=True)
    ]
    assert Q(16, 33) < Q(1, 2)
    contrast = 4 * EPS / 20 * 68 * Q(33, 1000)
    assert contrast > Q(4, 10000)
    assert Q(3, 10**7) / (contrast - Q(2, 10**7)) < Q(1, 1000)
    assert Q(68, 73) - Q(40, 71) > Q(108, 300)
    return bounds


def enclosure():
    # The control leaves total work fixed but redistributes the contact terms.
    p = held.r.price
    db = json.loads((p.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, lap = p.chart(db, 5)
    L, M, H = held.r.MATCHED
    charge = Matrix([int(i in L) - 2 * int(i in M) + int(i in H) for i in ids])
    v = lo * charge
    z = zeros(lap.rows - len(ids), 1)
    assert hi * charge == v and lap * v.col_join(z) == charge.col_join(z)
    volts = dict(zip(ids, map(Q, v), strict=True))
    g, d = held.gradients()
    ctrl = {e: volts.get(e[0], 0) - volts.get(e[1], 0) for e in d}
    assert all(not ctrl[k] or g[k] for k in g)
    assert sum(abs(ctrl[k] * d[k]) for k in g) > 0
    tv = []
    for ratio in (Q(0), Q(16, 33)):
        terms = [(g[e] - ratio * ctrl[e]) * d[e] / 12 for e in d]
        assert sum(terms) == W
        tv.append(sum(map(abs, terms)) / W)
    assert max(tv) == Q(4299, 1870)
    return str(max(tv))


def run(full=False):
    raw = (held.HERE / "readings.json").read_bytes()
    receipt = held.run(full)
    assert json.loads(raw) == receipt
    patch, x, alt, u, vectors = centres()
    bounds = limits(patch, x, alt, u, vectors)
    # Equal Z spacings give the same first-derivative budget for p-r q
    # as for p. The signed mixture loses less than the existing bin allowance.
    assert (Z * x * Matrix([1, -2, 1]))[0] == 0
    assert Q(49, 33) * 6 * 1024 < 12288 and 2 * Q(49, 33) * (140 + 64 + 204) / 408 < 4
    edges = [tuple(patch["taps"][j][:4:3]) for j in joint.OUT]
    rows, _ = joint.field(edges)
    rate = joint.stationary(rows, joint.moments(patch), edges)
    assert Q(rate["absolute_error_less_than"]) == Q(1, 1250)
    return dict(
        release=receipt["release"],
        run=receipt["run"],
        manifest_sha256=receipt["manifest_sha256"],
        retained_sha256=sha256(raw).hexdigest(),
        contacts=list(joint.OUT),
        idle_204=pair.pack(204 * x.T),
        alternate_idle_204=pair.pack(204 * alt.T),
        stationary_shift=list(map(str, u)),
        work=str(W),
        total_variation_over_work_upper=enclosure(),
        half_variance_slope=str(K),
        log_volume_work=bounds[0],
        log_volume_control=bounds[1],
        alternate_work=bounds[2],
        alternate_control="0",
        adjustment_upper="16/33",
        residual_log_area_interval=[str(-K / 71), str(-K / 73)],
        capacity_relative_to_area_error_below="1/20",
        repeated_fraction_error_above=str(K / 300),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Checked the two resolution volumes and the area contrast.")
    else:
        print(json.dumps(result, indent=2))
