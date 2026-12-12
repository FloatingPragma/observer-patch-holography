"""Compare a compact receiver with any group that retains its observations."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from ....particles.observer_census.replay import PIN, RELEASE, RUN
from ...receipts import matches
from ...row_26.catalogue_source.measure import CAT, inventory, source_data

HERE = Path(__file__).resolve().parent
iv = MPIntervalContext()
iv.dps = 50
UNIT = 10**12


def gram(pairs):
    """Eliminate duplicate faces by solving for the projection on a star basis.

    Use actual shared seam columns, without assuming orthogonality of
    touching groups. Project onto one or two directions at a time.
    """
    neighbours = defaultdict(set)
    columns, readings = {}, {}
    for a, b, lam, _, _, _, x, _, edges in pairs:
        neighbours[a].add(b)
        neighbours[b].add(a)
        col = {}
        for i, _, _, j, _, _, v, c, _ in edges:
            edge = min(i, j), max(i, j)
            sign = 1 if i < j else -1
            assert i != j and edge not in col
            assert readings.setdefault(edge, sign * v) == sign * v
            col[edge] = sign * c
        assert x == sum(c * readings[s] for s, c in col.items())
        columns[a, b] = lam, x, col
    by_lambda = defaultdict(F)
    projection = defaultdict(F)
    for a, adj in sorted(neighbours.items()):
        if a > min(adj):
            continue
        rows = [columns[a, b] for b in sorted(adj)]
        lam, x, u = rows[0]
        uu = sum(c * c for c in u.values())
        if len(rows) == 1:
            terms = [(F(x, uu), u)]
        else:
            assert len(rows) == 2
            ell, y, v = rows[1]
            assert lam == ell
            uv = sum(c * v.get(s, 0) for s, c in u.items())
            vv = sum(c * c for c in v.values())
            det = uu * vv - uv * uv
            assert det > 0
            terms = [(F(vv * x - uv * y, det), u), (F(uu * y - uv * x, det), v)]
        for w, col in terms:
            by_lambda[lam] += w * sum(c * readings[s] for s, c in col.items()) / 36
            for s, c in col.items():
                projection[s] += w * c
    # Certify the full normal equations, including every omitted comparison.
    for _, x, col in columns.values():
        assert sum(projection[s] * c for s, c in col.items()) == x
    assert sum(c * c for c in projection.values()) == 36 * sum(by_lambda.values())
    return {str(k): str(v) for k, v in sorted(by_lambda.items())}


def interval(v):
    """Propose the grid point in binary64, check both edges at 50 digits."""
    k = round(float(v.mid) * UNIT)
    if not (k - 1 < v * UNIT and v * UNIT < k + 1):
        raise ArithmeticError("enlarge or recenter the output interval")
    return [k - 1, k + 1]


def displacement(energy):
    value = iv.mpf(0)
    for key, e in energy.items():
        lam = iv.mpf(key)
        q = F(e)
        if q < 0 or not (0 < lam < 36):
            raise ValueError("need a positive stable oscillator and nonnegative work")
        value += iv.mpf(q.numerator) / q.denominator / iv.sqrt(lam * (1 - lam / 36))
    return value


def local(n, t):
    """Information about a binary input in a pair of pure oscillator records."""
    hit = 1 - iv.exp(-n)
    delta = iv.sqrt(1 - 4 * t * (1 - t) * hit)
    q = (1 - delta) / 2
    h = -q * iv.ln(q) - (1 - q) * iv.ln(1 - q)
    slope = (1 - 2 * t) * hit * iv.ln((1 - q) / q) / delta
    return hit, h, slope


def compare(energy):
    n = displacement(energy)
    t = iv.mpf(1) / 4
    hit, h, s = local(n, t)
    _, _, reverse = local(n, 1 - t)
    if not (s > 0 and abs(s + reverse) < iv.mpf("1e-44")):
        raise ValueError("failed orientation control")
    u0, u1 = -iv.ln(1 - t), -iv.ln(t)
    d0, d1 = h - t * s, h + (1 - t) * s
    lo, hi = d1 - u0, u1 - d0
    label = u1 - u0
    items = dict(
        mean_count=n,
        click=hit,
        local_information=h,
        local_slope=s,
        reverse_slope=reverse,
        label_slope=label,
        local_d0=d0,
        local_d1=d1,
        lower=lo,
        upper=hi,
        symmetric_ratio=label / s,
        min_common_error_at_double_radius=(2 * s - label) / 3,
    )
    if lo > 0:
        items["ratio"] = hi / lo
    return {k: interval(v) for k, v in items.items()}


def run():
    data = source_data()
    summary, rows = inventory(data)
    energy = gram(data[0])
    assert energy == summary["by_lambda"]
    pair = next(r for r in rows if r["X"])
    assert pair["face"] == [38077, 38078] and pair["u"] == [1, -1]
    # A balanced three-unit launch, distinct from the recorded projection.
    lam, N = pair["lam"], pair["N"]
    work = F(3**2 * lam * N, 2 * 18)
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        pairs_sha256=sha256((CAT / "pairs.json").read_bytes()).hexdigest(),
        scale=UNIT,
        weight="1/4",
        faces=pair["face"],
        shot_projection=pair["energy"],
        tour_energy=str(work),
        tour=compare({str(lam): str(work)}),
        projected_energy=energy,
        pooled=compare(energy),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--archive", type=Path, help="mounted observations root")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification requires assertions.")
    if (
        args.archive
        and sha256((args.archive / RUN / "manifest.json").read_bytes()).hexdigest()
        != PIN
    ):
        raise SystemExit("different archive")
    result = run()
    path = HERE / "comparison.json"
    if args.verify:
        if not matches(path, result):
            raise SystemExit("different compact comparison")
        print("compact comparison verified")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
