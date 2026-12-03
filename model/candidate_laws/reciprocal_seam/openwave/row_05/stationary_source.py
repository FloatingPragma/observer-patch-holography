"""Compare the parked charge's consecutive reciprocal seam records exactly."""

from fractions import Fraction
from itertools import pairwise, product
import json

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..row_01.seam_field.measure import DONOR, H, HOME, carrier, matvec


WAITS = 5


def records(field, edges):
    signed = tuple(Fraction(field.read(a, b), 3) for a, b in edges)
    assert all(value == -Fraction(field.read(b, a), 3)
               for (a, b), value in zip(edges, signed, strict=True))
    return signed


def shift(first, second):
    return tuple(a - b for a, b in zip(first, second, strict=True))


def prepare(edges, faces, compensator, outcome, route=()):
    initial = {(DONOR, compensator): -3} if outcome is not None else {}
    field = ElectricField(edges, initial, faces=faces)
    field.step(H)
    stocks = dict.fromkeys(sorted(field.divergence()), WEAK_UP)
    if outcome is None:
        return field, stocks

    stocks[DONOR], stocks[HOME] = DOUBLE, VACANT
    terms = repair_terms(DOUBLE, VACANT, field.read(DONOR, HOME))
    selected = tuple(term for term in terms if term.right == outcome)
    assert sum(abs(term.amplitude)**2 for term in selected) == Fraction(1, 2)
    term = selected[0]
    assert all((entry.left, entry.right, entry.flux) == (term.left, term.right, term.flux)
               for entry in selected)
    field.apply_term(DONOR, HOME, term)
    stocks[DONOR], stocks[HOME] = term.left, term.right
    settled = stocks.copy()
    for a, b in pairwise(route):
        moved = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, moved)
        stocks[a], stocks[b] = moved.left, moved.right
    assert stocks == settled
    return field, stocks


def observed_waits(field, stocks, edges, divergence, curl, initial, reference_port=None):
    """Record only signed links and check against independent block arithmetic."""
    expected = list(records(field, edges))
    magnetic = [-H * value for value in matvec(curl.T, initial)]
    snapshots = [tuple(expected)]
    charges = [Fraction(CHARGE_THIRDS[stocks[port]], 3) for port in range(len(divergence))]
    if reference_port is not None:
        charges[reference_port] += 1
    assert matvec(divergence, expected) == charges
    for _ in range(WAITS):
        quiet, = repair_terms(stocks[DONOR], stocks[HOME], field.read(DONOR, HOME))
        assert (quiet.left, quiet.right, quiet.amplitude, quiet.collar, quiet.flux) == (
            stocks[DONOR], stocks[HOME], 1, None, field.read(DONOR, HOME))
        field.apply_term(DONOR, HOME, quiet)
        field.step(H)
        magnetic = [b - H * c for b, c in zip(magnetic, matvec(curl.T, expected), strict=True)]
        expected = [e + H * c for e, c in zip(expected, matvec(curl, magnetic), strict=True)]
        read = records(field, edges)
        assert read == tuple(expected)
        assert matvec(divergence, read) == charges
        snapshots.append(read)
    return snapshots


def magnetic_contributions(snapshots):
    return [tuple(value / H for value in shift(nxt, prev)) for prev, nxt in pairwise(snapshots)]


def matter_signature(terms):
    return tuple((term.left, term.right, term.collar, term.amplitude) for term in terms)


def replay():
    edges, faces, divergence, curl, _, compensator, (remote, _), _ = carrier()
    loop = (HOME, DONOR, 7, HOME)
    assert tuple(sorted(loop[:-1])) in faces
    initial = [Fraction(0)] * len(edges)
    initial[edges.index((DONOR, compensator))] = Fraction(-1)
    arms = {}
    for name, outcome, route in (
        ("parked_unit", WEAK_DOWN, ()),
        ("unit_at_donor", WEAK_UP, ()),
        ("blank", None, ()),
        ("forward_return", WEAK_DOWN, loop),
        ("reverse_return", WEAK_DOWN, loop[::-1]),
    ):
        field, stocks = prepare(edges, faces, compensator, outcome, route)
        incoming = [Fraction(0)] * len(edges) if outcome is None else initial
        reference = None if outcome is None else compensator
        arms[name] = observed_waits(field, stocks, edges, divergence, curl, incoming, reference)

    parked = arms["parked_unit"]
    forward = [shift(record, base) for record, base in zip(arms["forward_return"], parked, strict=True)]
    reverse = [shift(record, base) for record, base in zip(arms["reverse_return"], parked, strict=True)]
    loop_edges = set(pairwise(loop))
    assert forward[0] == tuple(int((a, b) in loop_edges) - int((b, a) in loop_edges) for a, b in edges)
    assert forward == [tuple(-value for value in row) for row in reverse]
    assert not any(map(any, arms["blank"]))

    first_kick = shift(forward[1], forward[0])
    # With the face kick held at its first nonzero comparison, the same
    # electric update adds a constant circulation. Read it on the same links.
    frozen = []
    for tick in range(WAITS + 1):
        values = [3 * (start + tick * kick) for start, kick in zip(forward[0], first_kick, strict=True)]
        field = ElectricField(edges, dict(zip(edges, values, strict=True)), faces=faces)
        frozen.append(records(field, edges))
    assert all(not any(matvec(divergence, frame)) for frame in frozen)
    frozen_contributions = magnetic_contributions(frozen)
    assert any(frozen_contributions[0]) and len(set(frozen_contributions)) == 1
    native_contributions = magnetic_contributions(forward)
    assert native_contributions != frozen_contributions
    assert any(row[remote] for row in native_contributions)

    seam = edges.index((DONOR, HOME))
    backgrounds = [3 * arms[name][0][seam] for name in ("forward_return", "reverse_return")]
    assert backgrounds[0] != backgrounds[1]
    for left, right in product(range(len(CHARGE_THIRDS)), repeat=2):
        first, second = (repair_terms(left, right, flux) for flux in backgrounds)
        assert matter_signature(first) == matter_signature(second)
        assert matter_signature([swap_term(left, right, backgrounds[0])]) == matter_signature(
            [swap_term(left, right, backgrounds[1])])

    source_contrast = [shift(a, b) for a, b in zip(parked, arms["unit_at_donor"], strict=True)]
    assert source_contrast[2][remote] == Fraction(-1, 81)
    source_contributions = magnetic_contributions(source_contrast)
    assert all(not (a == b == c and any(a)) for a, b, c in zip(
        source_contributions, source_contributions[1:], source_contributions[2:]))
    return {
        "reader": list(edges[remote]), "registered_step": str(H), "free_waits": WAITS,
        "unit": "elementary charge per declared step unit",
        "first_remote_source_flux_contrast_in_e": str(source_contrast[2][remote]),
        "source_placement_contributions": [str(row[remote]) for row in source_contributions],
        "forward_return_contributions": [str(row[remote]) for row in native_contributions],
        "reverse_return_contributions": [str(row[remote]) for row in magnetic_contributions(reverse)],
        "frozen_face_contributions": [str(row[remote]) for row in frozen_contributions],
        "complete_nonzero_constant_frozen_contribution": True,
        "blank_contributions": [str(row[remote]) for row in magnetic_contributions(arms["blank"])],
        "local_matter_inputs_compared": len(CHARGE_THIRDS)**2,
        "distinct_incident_fluxes_in_thirds": [str(flux) for flux in backgrounds],
        "sharp_material_and_collar_contrast": "0",
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
