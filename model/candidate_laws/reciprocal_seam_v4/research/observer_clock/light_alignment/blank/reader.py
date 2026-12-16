"""Compare a mobile purchase from blank with an independent electric calibration."""

from dataclasses import asdict
from fractions import Fraction
import json
from math import sqrt

import networkx as nx

from ..mobile import purchases
from . import spectrum


LOW, HIGH = .022, .028
TRIALS = 192
BIN = Fraction(1, 108*purchases.FINE)


def calibrate(chart, d, curl, graph, live, park):
    """Use only the supplied electric response on the reported reciprocal links."""
    routes = nx.single_source_shortest_path(graph, park)
    sites = sorted(live)
    # Minimum quadratic work on a unit network. No input from a payment
    # instrument, the mobile spectrum, or the inventory prices.
    fields = purchases.witnesses(chart, d, curl, [routes[x] for x in sites])
    scale = 108*purchases.SCALE**2
    inputs = {x: (lo, hi) for x, (lo, hi) in zip(sites, fields, strict=True)}
    base = max(hi for _, hi in inputs.values())
    offsets = {x: base-lo for x, (lo, _) in inputs.items()}
    span = max(hi+offsets[x]-base for x, (_, hi) in inputs.items())
    if not (min(offsets.values()) >= 0 and 0 <= span < scale/10**6):
        raise ValueError("Unresolved field compensation")
    return Fraction(base, scale), Fraction(span, scale), offsets


def leaf(added_units):
    """One link, no transverse write. The calibration uses both signs."""
    if not isinstance(added_units, int) or added_units < -9:
        raise ValueError("Check the unit charge price")
    exact = (9+added_units)*purchases.SCALE**2
    # Send a quarter of a bin extra. Even after the allowed input error
    # the remaining fraction stays inside the same displayed bin.
    for step in range(17):
        remainder = (step*purchases.SCALE**2-exact)*purchases.FINE + purchases.SCALE**2//4
        if remainder >= 0:
            return decode_leaf(step, remainder//purchases.SCALE**2)
    raise ValueError("The leaf switch refused every setting")


def decode_leaf(step, final):
    """From the two displayed levels, subtract the independently known field."""
    if step < 0 or final < 0:
        raise ValueError("A register level cannot be negative")
    centre = (step-9)*purchases.FINE-final
    return ((centre-1)*BIN, (centre+1)*BIN)


def remove_park(lower, upper, cap, spread):
    """Conditional on nonnegative holding costs. All inputs have the same unit."""
    if lower > upper or cap < 0 or spread < 0:
        raise ValueError("Inconsistent bill")
    return lower-cap-spread, upper


def response(modes, span, lower_units=0, dual_units=0):
    """Leave every setting fixed across alternate inventory laws."""
    units = lower_units+dual_units
    pair = units/108
    width = float(span)
    lower = modes.lower+pair
    upper = modes.trial+pair+width
    if not lower > LOW:
        raise ValueError("Low refusal is unresolved")
    if HIGH < lower:
        success, high_refusal = 0., True
    elif upper < HIGH:
        success, high_refusal = (HIGH-upper)/(HIGH-lower), False
    else:
        raise ValueError("High credit is unresolved")
    ceiling = float(leaf(units)[1])
    # If both holding costs are nonnegative, the parked one is in [0, ceiling].
    # The display cannot justify that hypothesis for a signed redistribution.
    return dict(leaf_excess_ceiling=ceiling, lower=lower, trial_ceiling=upper,
                low_refusal=True, high_refusal=high_refusal, high_hit_floor=success,
                high_miss_ceiling=(1-success)**TRIALS)


def experiment():
    chart, d, curl, graph, parks = purchases.survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    settings = {p: calibrate(chart, d, curl, graph, live, p) for p in parks}
    modes = spectrum.estimate(chart, live)
    records = []
    for p, (base, span, offsets) in settings.items():
        # The gradient-only control uses the identical incoming trial.
        overlap = max(0., modes.uniform_overlap-sqrt(float(span)/LOW))
        full = response(modes, span)
        alone = remove_park(full["lower"], full["trial_ceiling"],
                            full["leaf_excess_ceiling"], float(span))
        records.append(dict(park=p, neighbour=next(iter(graph[p])), base=float(base),
                            spread=float(span), controller_sites=len(offsets),
                            full=full, nonnegative_holding_interval=alone,
                            added=response(modes, span, 1, 1),
                            redistributed=response(modes, span, 1, -1),
                            gradient_low_hit_floor=overlap**2))
    return dict(manifest_sha256=purchases.bath.source.waves.step.PIN,
                modes=asdict(modes), records=records)


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
