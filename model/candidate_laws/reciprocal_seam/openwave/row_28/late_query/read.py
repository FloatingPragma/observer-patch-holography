"""Recoverability of one late query with free timing, routing and load counts."""

from fractions import Fraction as Q
from math import fsum, lgamma
import json

import numpy as np

from .collect import HERE, INFO, MANIFEST, RECEIPT, WITNESS, check, digest, metadata

P = Q("1.6309682414") / 4
N = 20 * 4**202


def log_small(q):
    """Exact enclosure using the positive odd series on [1,2]."""
    assert 1 <= q <= 2
    r = Q(q - 1, q + 1)
    s = 2 * sum(r**k / k for k in range(1, 42, 2))
    return s, s + 2 * r**43 / (43 * (1 - r * r))


def logs(q):
    assert q >= 1
    k = 0
    while q > 2:
        k += 1
        q /= 2
    return tuple(i + k * j for i, j in zip(log_small(q), log_small(Q(2)), strict=True))


def uncertainty(error):
    """Upper bound on h(error) + error log 2 in nats."""
    assert 0 < error < Q(2, 3)
    return error * logs(2 / error)[1] + (1 - error) * logs(1 / (1 - error))[1]


def full():
    # 20*3*(n-1)+19 dual steps, detours of at most 10*(4400-1) per step.
    diameter = (60 * (2**202 - 1) + 19) * 43990
    assert diameter + 3 < 17 * 10**66
    m = Q(93, 100) * N - 91149110 - 1
    # Public histograms include two counts per inlet per version.
    hist = (6 * diameter + 2) * 410
    assert N + 1 < 2**410
    delta = Q(1, 10**5)
    assert 2 * m * delta**2 > 400
    rare = logs(Q(7, 5))[0] + (Q(2, 7) - delta) * logs(Q(5))[0]
    fixed = Q("0.79628")
    assert (rare - fixed) * m - hist > 400
    error = Q("0.0876")
    deficit = fixed - P * N / m
    assert deficit > Q("0.35784")
    assert deficit - uncertainty(error) > Q("0.00017")
    return dict(
        per_unrevealed_address_log_placements_over=str(float(fixed)),
        conditional_nats_missing_per_address_over="0.35784",
        average_query_error_over=str(float(error)),
        carrier_nats_per_sphere_owner=str(float(P)),
        self_check_margin_over="0.00017",
    )


def summarize(t):
    a = t.reshape((-1, 3))
    a = a[a.sum(axis=1) > 0]
    n = a.sum(axis=1)
    major = a.max(axis=1)
    extension = fsum(
        lgamma(int(r.sum()) + 1) - fsum(lgamma(int(k) + 1) for k in r) for r in a
    )
    return dict(
        addresses=int(n.sum()),
        classes=len(a),
        mixed=int(np.sum(major < n)),
        correct_from_class=int(major.sum()),
        max_disagreements=int(np.minimum(n, 2 * (n - major)).sum()),
        permutation_log_nats=round(extension, 5),
        log_nats_per_address=round(extension / int(n.sum()), 10),
    )


def report(t):
    check(t)
    sample = json.loads(WITNESS.read_text())
    meta = metadata()
    assert sample["manifest_sha256"] == MANIFEST
    assert sample["journal_sha256"] == meta["files"][meta["journal"]]["sha256"]
    v, k = sample["version"], sample["inlet"]
    (a, x), (b, y) = sample["offset_and_load"]
    assert a < b and x != y and min(t[v, k, x], t[v, k, y]) > 0
    pilot = t[1:3001, :3].sum(axis=0)
    later = t[3001:, :3].sum(axis=0)
    guess = np.argmax(pilot, axis=1)
    return dict(
        release=meta["release"],
        manifest_sha256=sample["manifest_sha256"],
        inputs_sha256={
            p.name: digest(p) for p in [HERE / "DESIGN.md", RECEIPT, WITNESS, INFO]
        },
        home_excluded=True,
        remote=summarize(t[1:]),
        through_3000=summarize(t[1:3001]),
        after_3000=summarize(t[3001:]),
        early_majorities=guess.tolist(),
        held_correct=int(later[np.arange(3), guess].sum()),
        full_conditional=full(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    with np.load(RECEIPT) as f:
        result = report(f["arrivals"])
    print(json.dumps(result, indent=2))
