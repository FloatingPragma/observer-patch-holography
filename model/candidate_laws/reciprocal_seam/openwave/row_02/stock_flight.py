"""Can one released stock pass the original and the distant singlet comparison?

Read the complete Level 2 contact and sign table collected by observer zero.
The positions used for selection come exclusively from the sharp contact table.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ..row_04.check_quiet_swap import check, open_contacts


TABLE = Path(__file__).resolve().parents[1] / "row_04" / "quiet-swap-readings.tsv"
TABLE_HASH = "f461976c693272dc67a7ff0e0b5cf5ea9e7c04c286afc96a53f5b62c884982d2"
ARMS = ("restore", "swap", "product")
SIGN = {"-": -1, ".": 0, "+": 1}


def select(rows):
    _, services, births = open_contacts(rows)
    adjacent = {i: set() for i in rows}
    # A tag begins at the recorded strict formation. Prebirth contacts
    # contribute to enrolled adjacency but do not transport a future tag.
    origins = dict.fromkeys(rows)
    paths = {}
    settled = {}
    for depth, a, b, na, nb in services:
        adjacent[a].add(b)
        adjacent[b].add(a)
        strict = abs(na-nb) == 2
        for site, load in ((a, na), (b, nb)):
            previous_depth, incoming = settled.get(site, (0, load))
            check(previous_depth < depth and 0 <= load <= 2 and incoming == load,
                  "Contact depth or sharp load contradicts the preceding local service")
            settled[site] = (depth, 1 if strict else load)
        if strict:
            check(a not in paths and b not in paths, "A stock address has two strict births")
            check(origins[a] is None and origins[b] is None, "A birth replaced a tracked single")
            origins[a], origins[b] = a, b
            paths[a], paths[b] = [], []
        elif na == nb == 1:
            for sender, receiver in ((a, b), (b, a)):
                tag = origins[sender]
                if tag is not None:
                    paths[tag].append([depth, sender, receiver])
            origins[a], origins[b] = origins[b], origins[a]
    location = {origin: site for site, origin in origins.items() if origin is not None}
    check(len(location) == 2*len(births), "A released tag is unaccounted for")
    cases = []
    disposition = Counter()
    for a, b in births:
        for source, reference in ((a, b), (b, a)):
            destination = location[source]
            if location[reference] != reference:
                disposition["reference moved"] += 1
            elif destination == source or destination in adjacent[source]:
                disposition["fewer than two enrolled links"] += 1
            else:
                disposition["eligible"] += 1
                cases.append((source, reference, destination, paths[source], paths[reference]))
    return cases, disposition


def signs(rows, arm, reference, station):
    counts = {}
    total_weak = correlation = opposite = 0
    for axis in "XYZ":
        key = f"{arm}_{axis}"
        x, y = rows[reference][key], rows[station][key]
        check(len(x) == len(y) == 13 and set(x+y) <= set(SIGN), "Invalid sign panel")
        # All nine labelled outcomes per setting, including either aperture missing.
        joint = Counter(zip(x, y, strict=True))
        counts[axis] = [[joint[a, b] for b in SIGN] for a in SIGN]
        total_weak += sum(n for (a,b), n in joint.items() if a != "." and b != ".")
        correlation += sum(n*SIGN[a]*SIGN[b] for (a,b), n in joint.items())
        opposite += joint["+", "-"] + joint["-", "+"]
    # P_singlet = (Pweak x Pweak - X x X - Y x Y - Z x Z)/4.
    estimate = (Fraction(total_weak, 39) - Fraction(correlation, 13))/4
    return {"sign_counts": counts, "opposite": opposite, "singlet_estimate": str(estimate)}


def overlap(d):
    """Unnormalized embeddings of the two Bell subspaces in R x home x destination."""
    home = sp.zeros(d**3, d)
    away = sp.zeros(d**3, d)
    for i in range(d):
        for free in range(d):
            home[(i*d+i)*d+free, free] = 1
            away[(i*d+free)*d+i, free] = 1
    check(home.T*home == away.T*away == d*sp.eye(d), "Bell normalization")
    check(home.T*away == sp.eye(d), "Bell subspace overlap")
    return sp.Rational(1, d)


def flight_limit(home_probability, d):
    """Upper bound when both pairs test the same reference on matched copies."""
    check(isinstance(d, int) and d >= 2, "Reference dimension must exceed one")
    p = sp.Rational(home_probability)
    check(0 <= p <= 1, "Invalid home probability")
    c = sp.Rational(1, d)
    if p <= c**2:
        return sp.S.One
    return sp.expand((c*sp.sqrt(p) + sp.sqrt((1-c**2)*(1-p)))**2)


def run():
    source = TABLE.read_text(encoding="utf-8")
    check(sha256(source.encode()).hexdigest() == TABLE_HASH, "Wrong Level 2 sign or contact table")
    records = list(csv.DictReader(source.splitlines(), delimiter="\t"))
    rows = {int(row["address"]): row for row in records}
    check(len(rows) == len(records) == 317, "Missing or duplicate reporting address")
    cases, disposition = select(rows)
    check(sum(disposition.values()) == 40 and len(cases) == 1, "Changed release selection")
    source, ref, dest, route, reference_route = cases[0]
    # Selection excluded both the source and its neighbours. Two actual exchanges
    # therefore attain the shortest enrolled distance, without a metric assumption.
    check(not reference_route and len(route) == 2, "Changed two-contact witness or reference")
    panels = {
        arm: {name: signs(rows, arm, ref, target) for name, target in (("home", source), ("away", dest))}
        for arm in ARMS
    }
    perfect = {(a,s) for a in ARMS for s in ("home","away") if panels[a][s]["opposite"] == 39}
    check(perfect == {("restore","home"), ("swap","away")}, "Changed held-out sign coincidences")
    # For 13 independent copies per axis, geometric <= arithmetic mean,
    # P(all 39 opposite) <= ((q + 2F)/3)^39, where q <= 1 includes leakage.
    # One-sided simultaneous test over all six planned panels; no independence across arms needed.
    cutoff = Fraction(77, 100)
    check(6*((1+2*cutoff)/3)**39 < Fraction(1,100), "Incorrect fidelity confidence claim")
    for d in (2,5):
        c = overlap(d)
        check(flight_limit(1, d) == c**2 and flight_limit(c**2, d) == 1, "Wrong endpoints")
    return {"source": source, "reference": ref, "remote": dest, "enrolled_distance": len(route),
            "exchange_route_depth_sender_receiver": route,
            "orientations": dict(disposition), "outcome_order": list(SIGN),
            "panels": panels, "joint_99pct_lower_for_all_opposite": str(cutoff),
            "max_remote_if_perfect_home": {"weak": "1/4", "full_single_stock": "1/25"}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true", help="Run the same checks with concise output")
    args = cli.parse_args()
    result = run()
    if args.verify:
        print(f"Verified the complete release table and both Bell projectors; "
              f"source {result['source']}, reference {result['reference']}, receiver {result['remote']}.")
    else:
        print(json.dumps(result, indent=2))
