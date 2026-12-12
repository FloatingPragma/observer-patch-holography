"""Smallest local yes-or-no question on a uniform arrival inventory."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path
import numpy as np
from .. import read as frontier
from ....late_query import collect
from ....late_query.read import N, P, logs

HERE = Path(__file__).resolve().parent


def log_factorials(limit):
    unit = 10**18
    vals = [0]
    with localcontext() as ctx:
        ctx.prec = 30
        for i in range(1, limit + 1):
            vals.append(vals[-1] + int(Decimal(i).ln() * unit))
    return unit, vals


def observed(table):
    collect.check(table)
    r = json.loads((collect.HERE / "recall.json").read_bytes())
    assert collect.digest(collect.RECEIPT) == r["inputs_sha256"]["arrival.npz"]
    groups = table[1:, :3].reshape(-1, 3)
    size = groups.sum(axis=1)
    assert all(size > 0)
    m = int(sum(size))
    u, f = log_factorials(int(max(size)))

    def info(counts):
        # Each log n! has error below 2n/u. Round only after checking inequalities.
        a = sum(f[n] - f[k] - f[n - k] for n, k in zip(size, counts, strict=True))
        lo, hi = (Q(a + sign * 4 * m, u * m) for sign in (-1, 1))
        assert hi - lo < Q(1, 10**16)
        assert (hi < P) or (lo > P)
        assert round(lo, 10) == round(hi, 10)
        return dict(nats_per_address=float(round(lo, 10)), fits=hi < P)

    return dict(
        remote=m,
        groups=len(size),
        variable=int(np.sum((groups > 0).sum(axis=1) > 1)),
        minimum=info(groups.min(axis=1)),
        supported=info(np.where(groups > 0, groups, size[:, None]).min(axis=1)),
        fixed=[info(counts) for counts in groups.T],
    )


def entropy(x, upper):
    assert 0 < x < 1
    k = int(upper)
    return x * logs(1 / x)[k] + (1 - x) * logs(1 / (1 - x))[k]


def proof():
    f = frontier.record()
    assert f == json.loads((frontier.HERE / "record.json").read_bytes())
    assert f["total_failure_upper"] == "1e-100"
    reached = Q(f["exterior_fraction_lower"])
    groups = 3 * int(f["diameter_upper"]) + 1
    assert N + 1 < 2**410
    overhead = groups * 410
    assert overhead < Q(1, 10**40) * N
    q, delta = Q(1, 7), Q(1, 10**13)
    small = Q("0.9942107694")
    large = Q("0.9942107695")
    # Split a group at the first k addresses, selected independently of loads.
    k = int(small * N)
    assert k > 0 and k <= small * N < large * N < reached * N
    assert 2 * reached * N * delta**2 - 2 * groups > 400
    assert 2 * k * delta**2 > 400
    cost = small * entropy(q + delta, True)
    assert P - cost > Q("7e-13")
    h = entropy(q, False)
    lower = h * (large - 7 * delta) - Q(overhead, N)
    assert lower - P > Q("3e-11")
    all_lower = h * (reached - 7 * delta) - Q(overhead, N)
    error = Q("0.000113")
    penalty = entropy(error, True)
    assert all_lower > Q("0.40888596")
    assert (h - penalty) * reached - 7 * delta * h - Q(overhead, N) - P > Q("7e-6")
    return dict(
        per_owner=float(P),
        vacancy_nats=float(h),
        fraction_floor_fits=str(float(small)),
        fraction_ceiling_excluded=str(float(large)),
        all_reached_per_owner_over="0.40888596",
        mean_error_over=str(float(error)),
        failure_under="2e-100",
    )


def record():
    with np.load(collect.RECEIPT) as r:
        counts = observed(r["arrivals"])
    meta = collect.metadata()
    return dict(
        release=meta["release"],
        manifest_sha256=collect.MANIFEST,
        journal_sha256=meta["files"][meta["journal"]]["sha256"],
        arrival_sha256=collect.digest(collect.RECEIPT),
        archive_counts=counts,
        independent_branch=proof(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    args = ap.parse_args()
    if args.mounted:
        tab, pair = collect.read(args.mounted)
        with np.load(collect.RECEIPT) as r:
            assert np.array_equal(tab, r["arrivals"])
        assert pair == json.loads(collect.WITNESS.read_bytes())
    print(json.dumps(record(), indent=2))
