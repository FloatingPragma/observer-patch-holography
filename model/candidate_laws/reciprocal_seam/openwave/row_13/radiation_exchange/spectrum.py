"""Exact work spectrum and finite-resolution controls on one registered chart."""

import argparse
from bisect import bisect_left
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as sp
from ...row_04.equal_visit import acquire

HERE = Path(__file__).resolve().parent
X = sp.Symbol("x")
PRIMES = (293, 331)


def polynomial(mounted=False):
    t, C, A, _, _, source = acquire.chart(1, mounted)
    assert len(t.owners) == 80 and len(t.seams) == 105 and len(A) == 27
    h = sp.Matrix(C.toarray().astype(int))
    assert h.rank() == 26
    area = sp.diag(*map(sp.Rational, t.areas))
    assert area * sp.ones(27, 1) == sp.Matrix([sp.Rational(round(a * 6), 6) for a in A])
    lap = area.inv() * h.T * h
    # These eigenvalues are squared quanta in the c5 work ledger.
    char = (4 * lap - lap * lap / 9).charpoly(X).as_expr()
    assert char.subs(X, 0) == 0
    square = sp.Poly(sp.cancel(char / X), X)
    assert square.degree() == 26 and square.TC() != 0
    p = sp.Poly(square.as_expr().subs(X, X**2), X)
    return p.clear_denoms(convert=True)[1].primitive()[1], source


def degrees(p, prime):
    f = sp.Poly(p.as_expr(), X, modulus=prime)
    assert f.degree() == 52 and f.gcd(f.diff()).degree() == 0
    return sorted(g.degree() for g, _ in f.factor_list()[1])


def certify(p):
    assert p.as_expr().subs(X, -X) == p.as_expr() and p.TC() != 0
    results = [degrees(p, k) for k in PRIMES]
    assert results == [[2, 25, 25], [52]]
    return results


def scan(p):
    # Rigorous root intervals ordered by increasing work.
    ints = [
        z for z, n in p.intervals(eps=sp.Rational(1, 10**28)) if z[0] > 0 and n == 1
    ]
    assert len(ints) == 26 and ints[0][0] > 2 and ints[-1][1] < 6
    unit = 10**20
    assert all(int(a * unit) == int(b * unit) for a, b in ints)
    nums = [int(a * unit) for a, b in ints]
    result = []
    for n in (1, 2, 3):
        ids = list(combinations_with_replacement(range(26), n))
        sums = sorted((sum(nums[z] for z in y), y) for y in ids)
        candidates = []
        for x, finish in sums:
            t = bisect_left(sums, (x + (unit + 17) // 18, ()))
            for y, start in sums[max(t - 1, 0) : t + 1]:
                candidates.append((abs(18 * (y - x) - unit), start, finish))
        best, start, finish = min(candidates)
        assert best > n * 18

        def diff(a):
            return sum(ints[z][a] for z in start) - sum(ints[z][1 - a] for z in finish)

        lo, hi = diff(0) - sp.Rational(1, 18), diff(1) - sp.Rational(1, 18)
        assert hi < 0 or lo > 0
        result.append(
            dict(
                quanta=n,
                initial=[x + 1 for x in start],
                final=[x + 1 for x in finish],
                mismatch_floor_1e20=str(int(sp.floor(unit * lo))),
                mismatch_ceil_1e20=str(int(sp.ceiling(unit * hi))),
                all_pairs_abs_lower_1e20=str(best // 18 - n),
            )
        )
    return result


def compute(mounted=False):
    p, source = polynomial(mounted)
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=source,
        design_sha256=acquire.digest(HERE / "DESIGN.md"),
        coefficients=[str(x) for x in p.all_coeffs()],
        primes=list(PRIMES),
        degrees=certify(p),
        examples=scan(p),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = json.dumps(compute(args.archive), indent=2) + "\n"
    path = HERE / "spectrum.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Exact energy certificate checked.")
