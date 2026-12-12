"""Count grants by their actual four-child nomination and bound their joint returns."""

from fractions import Fraction as Q
from math import isqrt
from itertools import product
import json
from .price import BUDGET, run
from ..counted_pool import counted as c

P = c.P
TOL = Q(1, 100000)
LOG2 = Q(69315, 100000)
# All costs in nats. Convention 5 = held Choi pair, 2 = formed singlet.
COUNTED = {5: Q(2035, 1000), 2: Q(2001, 1000)}
HANDS = {n: Q(BUDGET[n][0], 1000) + Q(3, 10) for n in (5, 2)}


def prices():
    """Check a subprobability assignment to the four exposure classes."""
    for n in (5, 2):
        # exp(-added cost) bounded from above by the reciprocal Taylor sum.
        total = 0
        for v in BUDGET[n][1:]:
            x = COUNTED[n] - Q(v, 1000)
            assert 0 < x < 3
            y = Q(1)
            for k in range(18, 0, -1):
                y = 1 + x * y / k
            total += 1 / y
        assert total < 1
    assert c.ln(2) < LOG2


def ceilings():
    p = Q(15, 16) ** 2
    weights = [Q(0)] * 4
    held = Q(0)
    for mask in product((0, 1), repeat=3):
        prob = p ** sum(mask) * (1 - p) ** (3 - sum(mask))
        names = [i for i, bit in enumerate(mask + (mask[0],)) if bit]
        for a in names:
            v = prob / (4 * len(names))
            weights[a] += v
            # Receiver must refuse a held sender if it has an opposite
            # neighbour with no other possible partner. Bound the union of
            # those events conditional on the receiver being an extreme.
            count, edge = (2, p) if a == 3 else (sum(mask) - 1, Q(1))
            loss = count * edge / 7 * Q(6, 7) ** 2 - int(count == 2) * (edge / 7) ** 2
            held += v * Q(5, 7) * (1 - Q(2, 7) * loss)
    assert sum(weights) == (1 - (1 - p) ** 3) / 4
    assert weights[0] < weights[1] == weights[2]
    w = 1 - p / 7
    # Each external edge has exactly one lower address. Use a supporting
    # line at one higher external neighbour and the most adverse orientation.
    f = 1 - Q(6, 7) * w
    slope = Q(6, 7) * w * (1 - w)
    assert all(1 - Q(6, 7) * w**j <= f + slope * (j - 1) for j in (0, 1, 2))
    formed = Q(2, 7) * (sum(weights[:3]) * f + (weights[1] - weights[0]) * slope)
    births = (1 - w**3) / 7
    # At most one independent load, a ballot rank (implemented by iid
    # priorities), or an enrollment edge is revealed in each increment.
    # Each can affect only proxy indicators within 4 links of one endpoint.
    changes = 2 * (1 + 3 * (2**4 - 1))
    assert 91149111 * changes < c.N * TOL / 2
    assert 2 * (c.N * TOL / 2) ** 2 / (5 * c.N * changes**2) > 402
    return [x + TOL for x in (births, held, formed)]


def finite(owners, g):
    # Variance <= 40^2/4 for the local price including the label or hand ratio.
    # Tail at 40 sqrt(g) <= 1/4. Success 0.99 then leaves at least 0.245.
    assert c.ln(Q(1, 1) / Q(".245")) < 2
    return Q(40 * (1 + isqrt(g)) + 2, owners)


def rate(bound, counts, tail):
    k, h, f = counts
    return k * LOG2 + h * bound[5] + f * bound[2] + tail


def measure():
    prices()
    assert c.digest(c.CUT / "manifest.json") == c.RUN
    assert c.digest(c.RUNS / "manifest.json") == c.SMALL
    m = json.loads((c.CUT / "manifest.json").read_bytes())
    for label, filename in [("native", "coupled_run"), ("electric", "electric_run")]:
        assert c.digest(c.RS / f"coupled/{filename}.cpp") == m[f"{label}_kernel_sha256"]
    path = c.CUT / "material/summary.json"
    assert (
        c.digest(path) == m["files"]["level202-r7904/material/summary.json"]["sha256"]
    )
    s = json.loads(path.read_text())
    n = s["reported_owners"]
    g = s["core_probe_status_counts"][1]
    k = s["strict_all_owners"]
    assert n == m["reporting_owners"]
    counts = ceilings()
    tail = finite(c.N, c.N // 4)
    assert tail < 1 / Q(10**50)
    policies = {"all_counts": COUNTED, "hands": HANDS}
    full = {}
    report = {}
    for label, book in policies.items():
        full[label] = c.ceil6(rate(book, counts, tail))
        assert book[5] > book[2]
        report[label] = c.ceil6(rate(book, (Q(k, n), Q(g, n), 0), finite(n, g)))
        assert full[label] < P and report[label] < P
    # Retain independent candidates but allow the priority and enrollment
    # arrangement to be arbitrary before the loads. The two policies differ.
    independent = (Q(".051421"), Q(5, 28) + Q(".0001"), Q(254, 2401 * 4) + Q(".0001"))
    loose = {
        key: c.ceil6(rate(book, independent, tail)) for key, book in policies.items()
    }
    assert loose["hands"] < P < loose["all_counts"]
    return dict(
        release=m["release"],
        manifest_sha256=c.RUN,
        table_sha256=c.TABLE,
        small_manifest_sha256=c.SMALL,
        n_count_grants_births=[n, g, k],
        finite_penalty_per_reporter=c.ceil6(finite(n, g)),
        quarter_area=str(P),
        success_minimum=".99",
        N=str(c.N),
        upper_birth_held_formed=[c.ceil6(v) for v in counts],
        full=full,
        report=report,
        without_star_statistics=loose,
        certificate_dimension_label_words_rank_bound_millinats=run(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(measure(), indent=2))
