"""Local steady electric comparison at a single distant listener."""

import argparse
import json
from math import pi, sqrt
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import sympy as sp
from ..local_flight import local
from ..equal_visit import acquire as src

HERE = Path(__file__).resolve().parent
CHAIN = (4, 0, 3, 1)
LEAVES = (12, 19, 45)
EPS = 1e-6


def potentials(t, D):
    B = sp.Matrix(D.toarray().astype(int))
    L = B * B.T
    rhs = B[:, t.seams.index(local.PAIR)]
    v = sp.Matrix([0, *(L[1:, 1:].inv() * rhs[1:, :])])
    assert L * v == rhs
    return [F(x) for x in v]


def value(p, x, guards=LEAVES):
    return sum(p[g] for g in guards) - 3 * p[x]


def positive(t, C):
    # Reciprocal quadratic factors for every nonzero line, stride two.
    # Divide out the null line whose cosine is one.
    c = sp.Matrix(C.toarray().astype(int))
    A = sp.diag(*[sp.Rational(y) for y in t.areas])
    L = A.inv() * c.T * c
    T = sp.eye(len(t.areas)) - L / 18
    x, z = sp.symbols("x z")
    f = sp.Poly(
        sp.cancel((4 * T * T - 2 * sp.eye(T.rows)).charpoly(x).as_expr() / (x - 2)), x
    )
    coeffs = (
        sp.Poly(
            sum(
                b * z**i * (1 + z * z) ** (26 - i) for i, b in enumerate(f.all_coeffs())
            ),
            z,
        )
        .clear_denoms(convert=True)[1]
        .primitive()[1]
        .all_coeffs()
    )
    nums = list(map(int, coeffs))
    assert len(nums) == 53 and nums == nums[::-1] and min(nums) > 0
    return nums


def setting(low, delta, bits):
    # Only earlier local pointer signs enter. A booked transfer reverses
    # parity on this path, so the last offset uses the opposite parity.
    gain = pi / float(delta)
    if not bits:
        return gain, low
    parity = bits[0] if len(bits) == 1 else 1 - bits[0]
    return gain / 2, low + parity * delta


def decode(bits):
    a, b, c = bits
    return [CHAIN[a + 2 * b], CHAIN[1 - a + 2 * c]]


def obstruction(p, C, t):
    # Distinct ordered contacts with a matching absolute level and translation.
    rows = []
    prev = None
    for x, y, guards in [(1, 3, (18, 25, 40)), (3, 0, (1, 16, 40))]:
        line = t.seams.index(tuple(sorted((x, y))))
        signed = (1 if x < y else -1) * C.getrow(line).toarray()[0]
        if rows:
            np.testing.assert_array_equal(signed, prev)
        prev = signed
        rows.append(
            dict(
                source=[x, y],
                guards=list(guards),
                steady=[str(value(p, i, guards)) for i in (x, y)],
            )
        )
    assert rows[0]["steady"] == rows[1]["steady"]
    return rows


def run(mounted=False):
    t, c, a, D, strict, sha = src.chart(1, mounted)
    src.check_operations()
    prev = local.HERE / "result.json"
    old = json.loads(prev.read_bytes())
    assert old["archive_sha256"] == sha and old["manifest_sha256"] == src.PINS[0]
    assert old["records"][0]["owners"] == [1, 3] and strict[1, 3] == 1
    f = local.Field(c.toarray(), a, t.seams, 1)
    assert tuple(t.owners) == tuple(range(80))
    nodes = sorted(
        {int(q) for i, r in enumerate(t.seams) if c.getrow(i).nnz for q in r}
    )
    assert len(nodes) == 76 and not set(nodes).intersection(LEAVES)
    p = potentials(t, D)
    closest = min(
        (abs(value(p, i) - value(p, j)), i, j) for i in nodes for j in nodes if i < j
    )
    assert closest[0] > F(1, 10000)
    levels = [value(p, i) for i in CHAIN]
    delta = levels[1] - levels[0]
    assert delta > 0 and all(z == levels[0] + i * delta for i, z in enumerate(levels))
    nums = positive(t, c)
    weights = np.array([n / sum(nums) for n in nums])
    r = f.phase**2
    assert np.max(abs(np.polynomial.polynomial.polyval(r, weights))) < 1e-12
    s = f.field[t.seams.index(local.PAIR)]
    std = np.linalg.norm(s)
    assert std < 2.57
    records = []
    for i, j in [(i, j) for i in range(4) for j in range(4) if abs(i - j) == 1]:
        x, y = CHAIN[i], CHAIN[j]
        key = tuple(sorted((x, y)))
        left, right, w = (5, 4, 3) if x < y else (4, 5, -3)
        swap = src.swap_term(left, right, 0)
        assert (swap.left, swap.right, swap.flux) == (right, left, w)
        assert (
            w / 3 * c.getrow(t.seams.index(key))
            != (1 if j < i else -1) * c.getrow(t.seams.index((1, 3)))
        ).nnz == 0
        a, b = local.arms(f, key)
        z = np.vdot(a, b) - np.vdot(a, a)
        flag = -np.expm1(z).real / 4
        assert abs(flag - old["records"][0]["flag"]) < 1e-10
        assert np.linalg.norm(3 * f.write[:, t.seams.index(key)]) < 0.3
        fields = [levels[i], levels[i], levels[j]]
        bits = []
        for v in fields:
            gain, zero = setting(levels[0], delta, bits)
            cos = np.cos(gain * float(v - zero))
            assert abs(abs(cos) - 1) < 1e-12
            bits.append(int(cos < 0))
        assert decode(bits) == [x, y]
        records.append(dict(source=[x, y], bits=bits))
    # Correction of any packet programme by a normalized DC comparison.
    cap = sqrt(local.CAP)
    packet_eps = 1e-10
    amp = sqrt(len(local.SLOTS)) * cap / 0.047
    err = packet_eps * 2.57 * amp
    assert (sqrt(10) + cap + 1e-3) * err < 3e-6
    lower = old["records"][0]["lower"] - 53 * 3e-6 - 1e-9
    assert lower > 0.9645
    assert (sqrt(2) + (cap + 1e-3) / 2 + 0.3) ** 2 < 25
    # Errors on the three later label comparisons.
    gain = pi / float(delta)
    bound = (gain * EPS * 2.57 * sqrt(4 * 25 + 2)) ** 2
    assert bound < 0.00016
    return dict(
        release=old["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        previous_sha256=src.digest(prev),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        listener=list(local.PAIR),
        guards=list(LEAVES),
        ladder=list(CHAIN),
        steady=list(map(str, levels)),
        spacing=str(delta),
        active=len(nodes),
        closest=[str(closest[0]), *closest[1:]],
        stride=2,
        weights=list(map(str, nums)),
        normalizer=str(sum(nums)),
        max_gain=round(gain, 7),
        vacuum_sd=round(float(std), 8),
        absolute_sum_error=EPS,
        wrong_label_upper=round(bound + 1e-10, 10),
        rate_stay=old["records"][0]["flag"],
        local_packet_lower=old["records"][0]["lower"],
        packet_filter_error=packet_eps,
        packet_sign_error=3e-6,
        corrected_packet_lower=round(lower, 10),
        bits=records,
        collision=obstruction(p, c, t),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = run(args.archive)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    assert data == json.loads(path.read_bytes())
    print("Stationary readings and all six directed labels checked.")
