"""Check the three location probabilities against the stationary bridge bank."""

import argparse
from cmath import exp
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam import electric

HERE = Path(__file__).resolve().parent
BANK = HERE.parent / "bridge_price" / "readings.json"
PEER = HERE.parents[1] / "row_23" / "stationary_bridge" / "records.json"
ARCHIVE = HERE.parents[2] / "runs" / "level3-seed2026120113.npz"
SPHERE = "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130"
MANIFEST = "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135"
# Order 2 is specified by the material label arriving at the former vacancy.
WORDS = {0: [(4, 5), (5, 4)], 6: [(5, 4), (4, 5)]}


def check_identity():
    """Conjugation on unit phases is inversion. Check both apparatus signs."""
    a, b, s = sp.symbols("a b s")
    h = sp.sqrt(2) / 2
    J = sp.Matrix([[0, h, -h], [h, s / 2, s / 2], [-h, s / 2, s / 2]])
    U = J * sp.diag(1, a, b)
    P = sp.diag(s, 1, 1)
    ref = U.subs({s: 1, a: a * s**2, b: b * s**2}, simultaneous=True)
    assert P * (s * U) * P.inv() == ref

    def norm(z):
        return z * z.subs({a: 1 / a, b: 1 / b})

    for sign in (1, -1):
        V = U.subs(s, sign)
        p, q, r = [1 - norm((V**n)[2, 2]) for n in (1, 2, 3)]
        assert p == sp.Rational(3, 4)
        assert sp.cancel(q - 1 + norm(2 + a + b) / 16) == 0
        rhs = norm(a - 1) * norm(a + b) * (4 + b + 1 / b) / 64
        assert sp.cancel(p * r - (q - p) ** 2 - rhs) == 0


def determinant(p):
    x, y, z = p
    return x * z - (y - x) ** 2


def order_check(left):
    terms = electric.repair_terms(left, 6 - left)
    assert len(terms) == 4
    for coin in (0, 1):
        arm = [z for z in terms if z.collar[0] == coin]
        labels = [(z.left, z.right) for z in sorted(arm, key=lambda z: abs(z.flux))]
        assert labels == WORDS[left]
        signs = {(z.left, z.right): 2 * z.amplitude for z in arm}
        assert [signs[p] for p in labels] == ([1, -1] if left == 0 else [-1, 1])


def readings(angles):
    """Closed form in relative phases, separate from the matrix replay."""
    a, b = (exp(-1j * float(x)) for x in angles)
    p = 0.75
    q = 1 - abs(2 + a + b) ** 2 / 16
    residual = abs(a - 1) ** 2 * abs(a + b) ** 2 * (4 + 2 * b.real) / 64
    return p, q, (residual + (q - p) ** 2) / p


def audit(bank):
    assert bank["manifest"] == MANIFEST
    assert bank["sphere"] == SPHERE == sha256(ARCHIVE.read_bytes()).hexdigest()
    contacts = {}
    with np.load(ARCHIVE, allow_pickle=False) as d:
        rows = d["primary_rows"]
        graph = [
            {int(j) for t, j in enumerate(js) if rows[i, t + 4] >> 4 != 3}
            for i, js in enumerate(d["neighbors"])
        ]
        for x, y in [(726, 1049), (100, 103)]:
            left = int(rows[x, 0]) * 3
            assert rows[x, 2] == rows[y, 2] == 2
            assert (
                d["neighbors"][x, rows[x, 3]] == y
                and d["neighbors"][y, rows[y, 3]] == x
            )
            inner, outer = sorted(graph[x] - {y}), sorted(graph[y] - {x})
            assert len(inner) == len(outer) == 2 and all(graph[i] == {x} for i in inner)
            contacts[x, y] = left, inner, outer
    for left in WORDS:
        order_check(left)
    required = set(product(contacts, [0, 1, 5], [1, 12], ["native", "echo", "action"]))
    N = bank["unit"]
    assert N == 10**13
    primary = {}
    errors = []
    for row in bank["rows"]:
        xy, site = tuple(row["contact"]), row["inside"]
        n, change = row["dwell"], row["changed"]
        required.remove((xy, site, n, change))
        left, inner, outer = contacts[xy]
        assert (row["inner"], row["outer"]) == (inner, outer)
        # Replay of the declared charges only. Counterfactuals fix WORDS too.
        q = electric.CHARGE_THIRDS
        words = [(left, 6 - left)] + WORDS[left]
        f, g, h = [q[i] + q[site] for i, _ in words]
        denominator = 216 if change == "action" else 108
        angles = [F(n * (x * x - f * f), denominator) for x in (g, h)]
        assert angles[0] == 0 and 0 < abs(angles[1]) <= 3
        jumps = [F(i, N) for i in row["jump"]]
        assert jumps[0] == F(3, 4) and 0 < jumps[1] < jumps[0]
        errors.append(abs(determinant(jumps)))
        assert (
            max(abs(x - float(y)) for x, y in zip(readings(angles), jumps, strict=True))
            < 4e-13
        )
        if left == 0 and site in (0, 1) and n == 1 and change == "native":
            primary[str(site)] = dict(
                labels=list(map(list, words)),
                radians=list(map(str, angles)),
                clicks=row["jump"],
                residual=str(determinant(jumps)),
            )
    assert not required and max(errors) < F(2, 10**12)
    return dict(
        count=len(errors),
        denominator=N,
        max_abs_residual=str(max(errors)),
        vacancy_side=primary,
    )


def controls():
    result = []
    for u in map(F, ["0", "-3", "-3/2", "-3/4", "-1", "-2", "3/2"]):
        v = -3 - u
        for spectator in (0, 1):
            angles = [(x * x + 2 * x * spectator) / 108 for x in (u, v)]
            # Rational radians exclude odd multiples of pi and nonzero full turns.
            zero = angles[0] == 0
            p = readings(angles)
            assert (abs(determinant(p)) < 1e-14) == zero
            result.append(
                dict(
                    u=str(u),
                    v=str(v),
                    spectator=spectator,
                    radians=list(map(str, angles)),
                    exact_zero=zero,
                    jump=[round(x, 12) for x in p],
                    residual=0 if zero else round(determinant(p), 12),
                )
            )

    # Gain 2 pi/5. Compare the two blank-relative phases modulo a full turn.
    def turns(u, x):
        return [((y * y + 2 * x * y) % 5) for y in (u, -3 - u)]

    alias = [turns(5, x) for x in (0, 1)]
    assert alias == [turns(0, x) for x in (0, 1)] == [[0, 4], [0, 3]]
    return result, alias


def crosscheck(bank):
    other = json.loads(PEER.read_bytes())
    audit(other)

    def by_panel(d):
        return {
            (tuple(r["contact"]), r["inside"], r["dwell"], r["changed"]): r["jump"]
            for r in d["rows"]
        }

    original = by_panel(other)
    for key, jumps in by_panel(bank).items():
        assert all(abs(a - b) <= 3 for a, b in zip(jumps, original[key], strict=True))


def run(peer=False):
    if not __debug__:
        raise RuntimeError("Assertions required")
    check_identity()
    raw = BANK.read_bytes()
    bank = json.loads(raw)
    if peer:
        crosscheck(bank)
    control, alias = controls()
    return dict(
        manifest=MANIFEST,
        bank=sha256(raw).hexdigest(),
        design=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        recorded=audit(bank),
        fixed_labels=control,
        alias_fifths_of_a_turn=alias,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--peer", action="store_true")
    print(json.dumps(run(parser.parse_args().peer), indent=2))
