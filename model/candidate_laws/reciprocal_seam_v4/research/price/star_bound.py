"""Arity and price of a filled star, keeping the original seven labels."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
import argparse
import json

from .study import G, Y, CHARGE_THIRDS, HERE, inputs

FIELD = F(1, 6)
# Two saturating assignments. Prices are per colour, upper and lower.
EXTREMES = ((F(0), FIELD, -FIELD), (-F(1, 54), F(0), F(1, 18)))


def count_changes(n):
    """Enumerate possible count changes before checking the invariant colour ray."""
    by_charge = defaultdict(set)
    for word in combinations_with_replacement(range(7), n):
        key = tuple(sum(axis[k] for k in word) for axis in (CHARGE_THIRDS, Y))
        count = (
            sum(1 <= k <= 3 for k in word),
            word.count(4) + word.count(6),
            word.count(5) + word.count(6),
        )
        by_charge[key].add(count)
    return sorted(
        {
            (a, b)
            for counts in by_charge.values()
            for a in counts
            for b in counts
            if a < b
        }
    )


def star_sum(filled_fraction, sign_change, field_change):
    """Conditional extraction on isolated conversion copies, no overlapping bookings."""
    if not 0 < filled_fraction <= 1:
        raise ValueError("Need a nonzero filled-star probability")
    return (G * sign_change - field_change) / filled_fraction


def endpoint(prices, gaps):
    c, u, lower = prices
    delta = 3 * c + u + lower
    return dict(
        colour_upper_lower=list(map(str, prices)),
        total_correction=str(delta),
        neutral_hole_total=str(FIELD + 3 * c + lower),
        lower_minus_upper=str(lower - u),
        nine_differences=[str(q + lower - u) for q in gaps],
    )


def run(mounted=False):
    header, digests, gaps, u_max = inputs(mounted)
    raw = (HERE.parent / "star/readings.json").read_bytes()
    star = json.loads(raw)
    if star["source"] != header or header["central_gateways"] != [16, 3, 4]:
        raise ValueError("Expected the same central star")
    cases = 0
    for trial in star["trials"]:
        idle, *waits = trial["reports"]
        for r in waits:
            prob = sum(r["probabilities"][1:])
            x = star_sum(
                prob,
                r["sign"] - idle["sign"],
                r["field"] - idle["field"],
            )
            # Some return controls almost never fill. Test the raw work
            # residual there, rather than amplifying roundoff by 1/P.
            if abs(prob * x) >= 2e-11:
                raise ValueError("Unbalanced conversion work")
            cases += 1
    return dict(
        source=header,
        star_sha256=sha256(raw).hexdigest(),
        reports_checked=cases,
        upper_recoil_sha256=digests,
        count_changes={str(n): count_changes(n) for n in range(1, 5)},
        minimum_hole_field=str(FIELD),
        at_zero_star_correction=[endpoint(p, gaps) for p in EXTREMES],
        needed_hole_price_above=float(FIELD) - u_max,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    print(json.dumps(run(p.parse_args().mounted), indent=2, allow_nan=False))
