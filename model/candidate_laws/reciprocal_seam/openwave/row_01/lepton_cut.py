"""Replay closed-cut charge on the LDC's archived lower-stock booking."""

import argparse
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from ..row_02.defect_comparison.electron_decision.identity import HERE as IDENTITY
from ..row_02.defect_comparison.electron_decision.identity import read_preparations
from ..row_02.defect_comparison.level202 import CERTIFICATE
from ..row_30.cross_level import level202_rows
from .charge_sector import discrepancy
from .closed_cut.native import port_record
from .closed_cut.read import edge, fieldput
from .regional_moments import calibrated_turns

OUT = Path(__file__).with_name("lepton-cut.json")
COLOUR = 1


def authenticate(material, cache):
    receipt = json.loads((IDENTITY / "identity.json").read_text())
    named, births, digests = read_preparations(cache or material, material)
    assert list(named) == receipt["original_source_partner_receiver"]
    assert digests == receipt["inputs_sha256"]
    source, partner, receiver = named
    assert births[0]["sharp_loads"] == [2, 0] and births[0]["formation_rank"] == 1
    reader = level202_rows(material, json.loads(CERTIFICATE.read_text()))
    nodes = {}
    pending = deque([(source, 0)])
    distances = {source: 0}
    while pending:
        owner, rank = pending.popleft()
        neighbours, row = reader(owner)
        nodes[str(owner)] = {"neighbours": list(map(int, neighbours)), "enrollment": int(row[7])}
        if rank == 3:
            continue
        for peer in neighbours:
            peer = int(peer)
            if peer not in distances:
                distances[peer] = rank + 1
                pending.append((peer, rank + 1))
    assert partner in distances and receiver in distances
    return {"identity_sha256": sha256((IDENTITY / "identity.json").read_bytes()).hexdigest(),
            "public_archive_digests": digests, "owners": list(named), "recorded_chart": nodes}


def chart(data):
    nodes = {int(k): tuple(v["neighbours"]) for k, v in data["recorded_chart"].items()}
    source, partner, receiver = data["owners"]
    outer_source = min(set(nodes[source]) - {partner, receiver})
    outer_receiver = min(set(nodes[receiver]) - {source, partner, outer_source})
    regions = [{source}, {source, outer_source}, {receiver}, {receiver, outer_receiver}]
    assert not regions[1] & regions[3] and all(partner not in r for r in regions)
    assert all(v in nodes for r in regions for v in r)
    enrol = {int(k): int(v["enrollment"]) for k, v in data["recorded_chart"].items()}
    for a, b in ((source, partner), (source, receiver)):
        assert (enrol[a] >> nodes[a].index(b)) & (enrol[b] >> nodes[b].index(a)) & 1
    for a, adjacent in nodes.items():
        for b in adjacent:
            if b in nodes:
                assert a in nodes[b]
    edges = {edge(a, b) for a, adjacent in nodes.items() for b in adjacent}
    exclusions = regions[1] | regions[3] | {partner}
    parents = {source: None}
    pending = deque([source])
    exterior = []
    while pending and len(exterior) < 3:
        a = pending.popleft()
        if a not in exclusions:
            exterior.append(a)
        for b in sorted(nodes[a]):
            if b in nodes and b not in parents:
                parents[b] = a
                pending.append(b)
    assert len(exterior) == 3

    def path_to(point):
        path = [point]
        while path[-1] != source:
            path.append(parents[path[-1]])
        return list(reversed(path))

    return regions, sorted(edges), [path_to(v) for v in exterior]


def signed_cuts(field, regions):
    result = []
    for region in regions:
        sides = [[a, b, port_record(f), port_record(field.read(b, a))]
                 for a, b, f in field.boundary(region)]
        assert all(v == -w for _, _, v, w in sides)
        flux = sum(parts[2] for parts in sides)
        result.append({"outward_and_reversed_thirds": sides, "cut_charge_thirds": flux})
    return result


def observe(field, regions, stocks):
    assert not discrepancy(field, stocks)
    result = signed_cuts(field, regions)
    for cut, region in zip(result, regions, strict=True):
        assert cut["cut_charge_thirds"] == sum(CHARGE_THIRDS[stocks.get(a, VACANT)] for a in region)
    return result


def run(data):
    _, _, charge = calibrated_turns()
    assert tuple(charge) == CHARGE_THIRDS
    source, partner, receiver = data["owners"]
    regions, edges, paths = chart(data)
    compensation = {path[-1]: COLOUR for path in paths}
    prepared = Counter()
    for path in paths:
        for a, b in pairwise(path):
            fieldput(prepared, a, b, -1)
    outcomes = {}
    half_control = None
    for label in (WEAK_DOWN, WEAK_UP):
        stocks = compensation | {source: DOUBLE, partner: VACANT, receiver: VACANT}
        field = ElectricField(edges, prepared)
        starting = observe(field, regions, stocks)
        branch = [r for r in repair_terms(DOUBLE, VACANT, field.read(source, partner)) if r.left == label]
        assert sum(abs(r.amplitude)**2 for r in branch) == Fraction(1, 2)
        chosen = branch[0]
        field.apply_term(source, partner, chosen)
        stocks[source], stocks[partner] = chosen.left, chosen.right
        before = observe(field, regions, stocks)
        delivery = swap_term(stocks[source], stocks[receiver], field.read(source, receiver))
        field.apply_term(source, receiver, delivery)
        stocks[source], stocks[receiver] = delivery.left, delivery.right
        arrived = observe(field, regions, stocks)
        for a, b in ((source, receiver), (partner, source)):
            quiet, = repair_terms(stocks[a], stocks[b], field.read(a, b))
            field.apply_term(a, b, quiet)
            stocks[a], stocks[b] = quiet.left, quiet.right
        stopped = observe(field, regions, stocks)
        assert stopped == arrived
        if label == WEAK_DOWN:
            changed_flux = Counter({(a, b): field.read(a, b) for a, b in edges})
            fieldput(changed_flux, source, receiver, Fraction(-3, 2))
            halves = ElectricField(edges, changed_flux)
            assert discrepancy(halves, stocks) == {source: Fraction(-3, 2), receiver: Fraction(3, 2)}
            half_control = signed_cuts(halves, regions)
            assert all(r["cut_charge_thirds"] == Fraction(-3, 2) for r in half_control)
        # These are comparisons on one conditional cohort per original
        # birth sign. The raw envelope evaluates both signs.
        for rows, expected in ((starting, [-3, -3, 0, 0]),
                               (before, [-3, -3, 0, 0] if label == WEAK_DOWN else [0] * 4),
                               (arrived, [0, 0, -3, -3] if label == WEAK_DOWN else [0] * 4)):
            assert [r["cut_charge_thirds"] for r in rows] == expected
        outcomes["lower" if label == WEAK_DOWN else "upper"] = {
            "exact_formation_weight": "1/2", "prepared": starting, "after_formation": before,
            "after_delivery": arrived, "after_completed_quiet_contacts": stopped,
            "received_charge_thirds": CHARGE_THIRDS[stocks[receiver]]}
    assert half_control is not None
    return {"scope": "Calibrated exterior and native source replay, booked crossing, then undriven quiet contacts. "
                     "The older archive authenticates the booking; this is a fresh electric comparison.",
            "archive": data, "enclosures": [sorted(r) for r in regions],
            "paths_to_three_fixed_compensating_colours": paths, "outcomes": outcomes,
            "separately_prepared_half_flux_meter_control": half_control}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert args.material or not args.write
    data = authenticate(args.material, args.cache) if args.material else json.loads(OUT.read_text())["archive"]
    raw = json.dumps(run(data), indent=2, allow_nan=False, default=str) + "\n"
    if args.write:
        OUT.write_text(raw)
    else:
        assert OUT.read_text() == raw, "Deposited lepton-cut records differ"
    print("Verified absolute closed-cut charge on both heralds of the Level 202 lepton booking.")
