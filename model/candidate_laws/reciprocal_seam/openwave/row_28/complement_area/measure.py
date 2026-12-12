"""The three complementary cuts of two adjoining Level 202 homes and the exterior."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import prod
from pathlib import Path

import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_28.joint_cut import (
    measure as joint,
)

HERE = Path(__file__).resolve().parent
P = sp.symbols("p q r")
MASKS = list(product((0, 1), repeat=3))


def entropy_table(singletons):
    """Pure bipartitions give the same value for a mask and its opposite."""
    tab = {}
    for mask in MASKS:
        if sum(mask) in (0, 3):
            tab[mask] = 0
        else:
            tab[mask] = singletons[mask.index(1 if sum(mask) == 1 else 0)]
    return tab


def expectation(tab):
    return sp.expand(
        sum(
            tab[mask]
            * prod(p if bit else 1 - p for p, bit in zip(P, mask, strict=True))
            for mask in MASKS
        )
    )


def check_general():
    a, b, c = sp.symbols("a b c")
    s = expectation(entropy_table((a, b, c)))
    assert s == s.subs({p: 1 - p for p in P}, simultaneous=True).expand()
    h = sp.hessian(s, P)
    assert h == sp.Matrix(
        [
            [0, c - a - b, b - a - c],
            [c - a - b, 0, a - b - c],
            [b - a - c, a - b - c, 0],
        ]
    )
    assert sp.expand(h.det() - 2 * h[0, 1] * h[0, 2] * h[1, 2]) == 0
    assert all(s.diff(p).subs(dict.fromkeys(P, sp.Rational(1, 2))) == 0 for p in P)
    weights = -h / 2
    assert weights * sp.ones(3, 1) == sp.Matrix([a, b, c])
    return h


def mask_test(singletons):
    tab = entropy_table(singletons)
    s = expectation(tab)
    h = sp.hessian(s, P)
    assert all(value.is_integer for value in h.eigenvals())
    return dict(
        values={"".join(map(str, key)): x for key, x in tab.items()},
        mean=str(s),
        hessian=h.tolist(),
        eigenvalues=sorted(
            [int(x) for x, n in h.eigenvals().items() for _ in range(n)]
        ),
    )


def record(archive=None):
    check_general()
    src = joint.record(archive)
    rows = dict(json.loads(joint.routes.PORTS.read_bytes())["rows"])
    panel = joint.routes.deposited()
    fixed = src["inside"]
    # Compare all signs separately, including the link between the two homes.
    singles = []
    for u in fixed:
        enrolled = [
            [v, status, panel[u][2][i]]
            for i, (v, _, status) in enumerate(rows[u])
            if status != 3
        ]
        assert panel[u][0] == 0 and sum(s for _, s, _ in enrolled) == 1
        assert [s for v, s, _ in enrolled if v in fixed] == [0]
        total = sum(f for _, _, f in enrolled)
        assert total in (0, -3) and total == panel[u][2][6]
        singles.append(
            dict(home=u, peer_service_sharp_shift=enrolled, negative_bit=total // -3)
        )
    faces, t, _, _ = joint.block(src["boundary_u_v_strict_sharp_change"])
    assert sp.ones(1, 3) * t == sp.zeros(1, 3) and t.rank() == 2
    # Equal absolute outward totals, two alternatives, separated within that plane.
    shifts = {
        (a, b): sp.Matrix([-3 * a, 0, -3 * b]) for a, b in product(range(2), repeat=2)
    }
    assert t.row_join(shifts[0, 1] - shifts[1, 0]).rank() == 2
    assert sorted(sum(v) for v in shifts.values()) == [-6, -3, -3, 0]
    lo, hi = src["mean_conditional_nats_billionths"]
    assert lo > 0
    report = mask_test((0, 0, 1))
    assert report["eigenvalues"] == [-1, -1, 2]
    s = expectation(entropy_table((0, 0, 1)))
    half = sp.Rational(1, 2)
    assert sp.solve([s.diff(p) for p in P], P) == dict.fromkeys(P, half)
    assert sp.expand(s.subs(dict.fromkeys(P, P[0])) - P[0] * (1 - P[0])) == 0
    # Two independent directions span a negative plane, even for unknown mixing.
    v = sp.Matrix([[1, 1], [-1, 0], [0, 1]])
    assert v.T * sp.hessian(s, P) * v == -v.T * v and v.rank() == 2
    # At the fixed outer centre the only possible overlap is 01 vs 10.
    # Resolve a residual current by subtracting the fixed opening divergences.
    # Units are charge thirds, with outward sign at the first home.
    decoders = []
    for a, b in ((0, 1), (1, 0)):
        decoders.append(
            dict(
                A=-3 * a,
                B=-3 * b,
                C=[-3 * (1 - a), -3 * (1 - b)],
                inner_plus_first_outer_minus_opening=-3 * a,
            )
        )
    assert all(decoders[0][k] != decoders[1][k] for k in decoders[0])
    # Retain this label at every mask. Its conditional probabilities have
    # the same two eigenvalues on every nontrivial cut.
    control = mask_test((1, 1, 1))
    assert control["eigenvalues"] == [-2, 1, 1]
    return dict(
        **{
            k: src[k]
            for k in (
                "release",
                "manifests",
                "ports_sha256",
                "panel_sha256",
                "declared_action",
            )
        },
        homes=singles,
        faces=faces,
        boundary_incidence=t.tolist(),
        s_nats_billionths=[lo, hi],
        conditional_in_units_of_s=report,
        negative_plane_columns=v.tolist(),
        stationary_probabilities=["1/2"] * 3,
        minimal_uniform_adjustment_nats=[str(F(x, 3 * 10**9)) for x in (lo, hi)],
        decoders_at_ambiguous_outer_total=decoders,
        common_outer_record_in_units_of_s=control,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    print(json.dumps(record(parser.parse_args().archive), indent=2, default=int))
