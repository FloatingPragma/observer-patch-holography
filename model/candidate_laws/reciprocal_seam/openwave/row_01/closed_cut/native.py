"""Replay the rank-10 Level 202 source with Reciprocal Seam's electric field."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ..regional_moments import calibrated_turns
from .read import DONOR, INSIDE, OUT, OUTSIDE, ROUTE, SHAPES, archive, chart, edge, fieldput, readedge


def port_record(flux):
    # Calibrate the existing ideal phase pointer in sixths of e so both
    # native thirds and independently supplied halves have exact settings.
    setting = 2 * Fraction(flux)
    assert setting.denominator == 1
    return Fraction(readedge(setting.numerator), 2)


def observations(field, regions, cuts):
    records = []
    for region, cut in zip(regions, cuts, strict=True):
        readings = [[a, b, port_record(field.read(a, b)), port_record(field.read(b, a))] for a, b in cut]
        assert all(forward == -reverse for _, _, forward, reverse in readings)
        outward = {(a, b, forward) for a, b, forward, _ in readings}
        assert outward == set(field.boundary(region))
        total = sum(forward for _, _, forward, _ in readings)
        assert field.enclosed(region) == total
        records.append({"paired_outward_inward_thirds": readings, "enclosed_thirds": total})
    return records


def moments(records):
    pairs = [(Fraction(reads[0]["enclosed_thirds"], 3),
              Fraction(reads[2]["enclosed_thirds"], 3)) for reads in records]
    n = len(pairs)
    return {"inside_mean": sum(a for a, _ in pairs) / n,
            "outside_mean": sum(b for _, b in pairs) / n,
            "inside_squared": sum(a*a for a, _ in pairs) / n,
            "outside_squared": sum(b*b for _, b in pairs) / n,
            "cross": sum(a*b for a, b in pairs) / n}


def nonzero_divergence(field):
    return {node: charge for node, charge in field.divergence().items() if charge}


def run(raw):
    _, _, calibrated_charge = calibrated_turns()
    assert tuple(calibrated_charge) == CHARGE_THIRDS
    original_cuts, compensators, loop = chart(raw)
    nodes = {int(a): [row[0] for row in data[-1]] for a, data in raw["native_rows"].items()}
    edges = sorted({edge(a, b) for a, neighbours in nodes.items() for b in neighbours})
    outside_region = frozenset((OUTSIDE, *nodes[OUTSIDE]))
    assert all(not region & outside_region for region in SHAPES)
    regions = (*SHAPES, outside_region)
    cuts = [[(a, b) for a, b, *_ in cut] for cut in original_cuts]
    cuts.append([(a, b) for a in sorted(outside_region) for b in nodes[a] if b not in outside_region])
    references = {path[-1]: 1 for path in compensators}
    assert all(DONOR not in region and not region.intersection(references) for region in regions)
    assert all({INSIDE, OUTSIDE}.isdisjoint({p for a, b in cut for p in (a, b)}) for cut in cuts)
    assert [len(cut) for cut in cuts] == [6, 7, 6]

    prepared = Counter()
    for path in compensators:
        for a, b in pairwise(path):
            fieldput(prepared, a, b, -1)
    circulation = prepared.copy()
    for a, b in loop:
        fieldput(circulation, a, b, 1)

    def replay(initial, *, coupled=True):
        cases = {}
        for material in ((WEAK_UP, WEAK_DOWN), (WEAK_DOWN, WEAK_UP)):
            field = ElectricField(edges, initial)
            local = dict.fromkeys(ROUTE, WEAK_UP)
            local[DONOR], local[ROUTE[0]] = DOUBLE, VACANT

            def check_local_balance():
                actual = {node: calibrated_charge[code] for node, code in local.items() if calibrated_charge[code]}
                assert nonzero_divergence(field) == actual | references

            check_local_balance()
            stages = {"before_birth": observations(field, regions, cuts)}
            terms = repair_terms(DOUBLE, VACANT, field.read(DONOR, ROUTE[0]))
            born = [term for term in terms if (term.left, term.right) == material]
            assert 2 * sum(abs(term.amplitude)**2 for term in born) == 1
            assert len({term.flux for term in born}) == 1
            if coupled:
                field.apply_term(DONOR, ROUTE[0], born[0])
            local[DONOR], local[ROUTE[0]] = born[0].left, born[0].right
            if coupled:
                check_local_balance()
            for index, (a, b) in enumerate(pairwise(ROUTE), 1):
                term = swap_term(local[a], local[b], field.read(a, b))
                if coupled:
                    field.apply_term(a, b, term)
                local[a], local[b] = term.left, term.right
                if coupled:
                    check_local_balance()
                if b in (INSIDE, OUTSIDE):
                    name = "inside_stop" if b == INSIDE else "outside_stop"
                    stages[name] = observations(field, regions, cuts)
            cases["charged" if material[1] == WEAK_DOWN else "neutral"] = stages
        return cases

    active = replay(prepared)
    loop_control = replay(circulation)
    disconnected = replay(prepared, coupled=False)
    blank = observations(ElectricField(edges), regions, cuts)

    # Independent metering reference. No half-charged material is posited.
    # Route two reference currents from the original donor with the same
    # compensated exterior and the same directed seam comparisons.
    halves = prepared.copy()
    for stop in (INSIDE, OUTSIDE):
        to_stop = ROUTE[:ROUTE.index(stop)+1]
        for a, b in pairwise((DONOR, *to_stop)):
            fieldput(halves, a, b, Fraction(3, 2))
    half_field = ElectricField(edges, halves)
    assert nonzero_divergence(half_field) == references | {INSIDE: Fraction(-3, 2), OUTSIDE: Fraction(-3, 2)}
    half_reference = observations(half_field, regions, cuts)

    def sums(readings):
        return [record["enclosed_thirds"] for record in readings]

    expected = {"before_birth": [0, 0, 0], "inside_stop": [-3, -3, 0], "outside_stop": [0, 0, -3]}
    for replayed in (active, loop_control):
        assert {stage: sums(readings) for stage, readings in replayed["charged"].items()} == expected
        assert all(sums(readings) == [0, 0, 0] for readings in replayed["neutral"].values())
    assert active["charged"]["inside_stop"][0] != loop_control["charged"]["inside_stop"][0]
    assert all(sums(readings) == [0, 0, 0] for branch in disconnected.values() for readings in branch.values())
    assert sums(blank) == [0, 0, 0]
    assert sums(half_reference) == [Fraction(-3, 2)]*3

    whole_moments = moments([active["charged"]["inside_stop"], active["charged"]["outside_stop"]])
    half_moments = moments([half_reference])
    assert whole_moments == {"inside_mean": Fraction(-1, 2), "outside_mean": Fraction(-1, 2),
                             "inside_squared": Fraction(1, 2), "outside_squared": Fraction(1, 2), "cross": 0}
    assert half_moments == {"inside_mean": Fraction(-1, 2), "outside_mean": Fraction(-1, 2),
                            "inside_squared": Fraction(1, 4), "outside_squared": Fraction(1, 4), "cross": Fraction(1, 4)}

    return {"source": [DONOR, ROUTE[0]], "archive_manifest_sha256": raw["run_digest"],
            "route": ROUTE, "regions": [sorted(region) for region in regions], "cuts": cuts,
            "native": active, "circulation_control": loop_control,
            "disconnected_control": disconnected, "blank": blank,
            "half_flux_calibration": half_reference, "equal_booked_stop_moments_in_e": whole_moments,
            "half_calibration_moments_in_e": half_moments}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path, help="Reauthenticate the compact chart against the Level 202 files")
    args = parser.parse_args()
    source = json.loads(OUT.read_text())["archive"]
    if args.material:
        assert archive(args.material) == source, "Level 202 input differs from the compact chart"
    print(json.dumps(run(source), indent=2, default=str))
