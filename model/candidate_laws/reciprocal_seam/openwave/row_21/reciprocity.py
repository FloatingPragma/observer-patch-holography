"""Test for an electric-field dependence of the original Level 202 weak charge's motion."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms, swap_term
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ..row_01.closed_cut.native import nonzero_divergence, port_record
from ..row_01.closed_cut.read import DONOR, OUT, ROUTE, archive, chart, edge, fieldput
from ..row_01.regional_moments import calibrated_turns


def enrolled_face(gateways, seam):
    a, b = seam
    start = a, next(slot for slot, row in enumerate(gateways[a]) if row[0] == b)
    here = start
    vertices = []
    for _ in range(6):
        a, slot = here
        vertices.append(a)
        b, back, _, _, rank, enrolled = gateways[a][slot]
        assert enrolled and rank > 0
        assert gateways[b][back][0:2] == [a, slot]
        here = b, (back + 1) % 3
        if here == start:
            assert len(vertices) in (5, 6) and len(set(vertices)) == len(vertices)
            assert tuple(vertices[:2]) == seam
            return tuple(vertices)
    raise ValueError("The archived receiving seam has no enrolled local face")


def single_face_record(link, circulation, face_size, steps):
    """Independent scalar recurrence for the one active face, in thirds of e."""
    h = Fraction(1, 3)
    previous = current = circulation
    for _ in range(steps):
        previous, current = current, (2 - h * h * face_size) * current - previous
    return link + (current - circulation) / face_size


def replay(raw):
    _, _, charge = calibrated_turns()
    _, compensators, _ = chart(raw)
    gateways = {int(a): data[-1] for a, data in raw["native_rows"].items()}
    edges = sorted({edge(a, row[0]) for a, links in gateways.items() for row in links})
    source, receiver = ROUTE[:2]
    seam = source, receiver
    face = enrolled_face(gateways, seam)
    face_edges = tuple(pairwise((*face, face[0])))
    enrolled = sorted({edge(a, row[0]) for a, links in gateways.items() for row in links if row[-1]})
    initial = Counter()
    for path in compensators:
        for a, b in pairwise(path):
            fieldput(initial, a, b, -1)
    references = {path[-1]: 1 for path in compensators}
    assert not {DONOR, source, receiver}.intersection(references)
    assert edge(*seam) not in initial

    def arm(sign, *, booked, source_charged=True):
        prepared = initial.copy()
        for a, b in face_edges:
            fieldput(prepared, a, b, sign)
        field = ElectricField(edges, prepared, faces=(face,))
        # The original lower tag is either at the outgoing mouth or at the
        # held partner selected by the strict write, from the same birth.
        material = {DONOR: DOUBLE, source: VACANT, receiver: WEAK_UP}
        material.update(dict.fromkeys(references, 1))

        def balance():
            assert nonzero_divergence(field) == {a: charge[label] for a, label in material.items() if charge[label]}

        def endpoint_records(*, digital=False):
            outward, inward = field.read(source, receiver), field.read(receiver, source)
            if digital:
                outward, inward = port_record(outward), port_record(inward)
            assert outward == -inward
            return {
                "donor_source_receiver_charge_in_e": [Fraction(charge[material[a]], 3) for a in (DONOR, source, receiver)],
                "receiving_seam_flux_in_e": [Fraction(value, 3) for value in (outward, inward)],
            }

        balance()
        write = repair_terms(DOUBLE, VACANT, field.read(DONOR, source))
        daughter = WEAK_DOWN if source_charged else WEAK_UP
        selected = [term for term in write if term.right == daughter]
        assert sum(abs(term.amplitude) ** 2 for term in selected) == Fraction(1, 2)
        assert len({(term.left, term.right, term.flux) for term in selected}) == 1
        product = selected[0]
        field.apply_term(DONOR, source, product)
        material[DONOR], material[source] = product.left, product.right
        balance()
        before = endpoint_records(digital=True)

        comparison = swap_term if booked else repair_terms
        result = comparison(material[source], material[receiver], field.read(source, receiver))
        term = result if booked else result[0]
        field.apply_term(source, receiver, term)
        material[source], material[receiver] = term.left, term.right
        balance()
        after = endpoint_records(digital=True)

        # Only the actual enrolled links receive ordinary comparisons. With
        # no post-birth doubles, every one is a completed quiet operation.
        initial_reading = field.read(*seam)
        initial_circulation = sum(field.read(a, b) for a, b in face_edges)
        for _ in range(4):
            field.step()
            for a, b in enrolled:
                left, right = (material.get(v, WEAK_UP) for v in (a, b))
                flux = field.read(a, b)
                quiet = repair_terms(left, right, flux)
                assert len(quiet) == 1
                term = quiet[0]
                assert (term.left, term.right, term.flux, term.amplitude, term.collar) == (left, right, flux, 1, None)
                field.apply_term(a, b, term)
            balance()
        assert field.read(*seam) == single_face_record(initial_reading, initial_circulation, len(face), 4)
        return {"birth": before, "after_comparison": after, "after_four_face_steps": endpoint_records(),
                "quiet_comparisons_checked": len(enrolled) * 4}

    records = {}
    for sign in (-1, 0, 1):
        for label, booked, charges_source in (
            ("ordinary", False, True), ("booked", True, True), ("neutral_booked", True, False)
        ):
            rec = arm(sign, booked=booked, source_charged=charges_source)
            launch, arrival, later = (rec[key] for key in ("birth", "after_comparison", "after_four_face_steps"))
            boundary = "receiving_seam_flux_in_e"
            material = "donor_source_receiver_charge_in_e"
            assert launch[boundary][0] == Fraction(sign, 3)
            assert arrival[boundary][0] - launch[boundary][0] == (1 if label == "booked" else 0)
            assert launch[material] == ([0, -1, 0] if charges_source else [-1, 0, 0])
            settled = {"ordinary": [0, -1, 0], "booked": [0, 0, -1], "neutral_booked": [-1, 0, 0]}
            assert arrival[material] == later[material] == settled[label]
            records[f"{sign:+d}/{label}"] = rec
    assert records["+1/ordinary"]["after_four_face_steps"] != records["-1/ordinary"]["after_four_face_steps"]
    return {
        "level202_archive_manifest_sha256": raw["run_digest"],
        "birth": [DONOR, source], "booked_receiving_seam": seam, "enrolled_face": face,
        "exterior_charge_references": references, "records": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path, help="Authenticate the compact birth chart against the archived Level 202 files")
    args = parser.parse_args()
    source_chart = json.loads(OUT.read_text())["archive"]
    if args.material:
        assert archive(args.material) == source_chart
    print(json.dumps(replay(source_chart), indent=2, default=str))
