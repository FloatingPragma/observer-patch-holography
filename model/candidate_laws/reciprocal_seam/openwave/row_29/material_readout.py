"""Material and reference records under an incident field translation on a fixed service schedule."""

from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction

import sympy as sp

from ...electric import CHARGE_THIRDS, DOUBLE, ElectricField, VACANT, repair_terms, swap_term
from ..row_04.phase_domain import require
from .finite_pulse import STEP, edge, sides
from .spatial_carrier import DONOR, HOME


def symbolic_currents():
    """Compare every native branch at two symbolic incoming words q and q+d."""
    q, d = sp.symbols("q d", real=True)
    records = {}
    for name in ("ordinary", "booked"):
        count = 0
        for a in range(len(CHARGE_THIRDS)):
            for b in range(len(CHARGE_THIRDS)):
                if name == "ordinary":
                    base, shifted = repair_terms(a, b, q), repair_terms(a, b, q + d)
                else:
                    base, shifted = (swap_term(a, b, q),), (swap_term(a, b, q + d),)
                for x, y in zip(base, shifted, strict=True):
                    require((x.left, x.right, x.amplitude, x.collar) == (y.left, y.right, y.amplitude, y.collar)
                            and x.prior_flux == q and y.prior_flux == q + d and sp.expand(y.flux - x.flux) == d,
                            "A translated incoming field changed a material operation")
                    count += 1
        records[name] = count
    return records


def reduced_matter(limbs, *, copy_reference=False):
    """Trace the field and the collars, keeping the complete material word and the held reference."""
    grouped = defaultdict(dict)
    for material, ref, collar, field, amplitude in limbs:
        environment = (collar, field, ref if copy_reference else None)
        output = (material, ref)
        grouped[environment][output] = grouped[environment].get(output, 0) + amplitude
    rho = defaultdict(lambda: sp.S.Zero)
    for column in grouped.values():
        for left, amplitude in column.items():
            for right, other in column.items():
                rho[left, right] += amplitude * sp.conjugate(other)
    require(sum(v for (a, b), v in rho.items() if a == b) == 1, "The material/reference instrument lost weight")
    return dict(rho)


def color_reference_probability(rho, landing):
    """Project the landed color and reference onto (|1,0> + |2,1>)/sqrt(2)."""
    total = 0
    for ((a, r), (b, s)), p in rho.items():
        if a[landing] == r+1 and b[landing] == s+1 and a[:landing]+a[landing+1:] == b[:landing]+b[landing+1:]:
            total += p / 2
    return total


def incident_field(chart, rings):
    """Keep both birth signs and collars as a reference-entangled color meets the mobilized birth stock."""
    route = chart.charge_paths[0]
    edges = tuple(sorted(chart.edges))
    sites = sorted({p for seam in edges for p in seam})
    stocks = dict.fromkeys(sites, 4)
    stocks[DONOR], stocks[HOME] = DOUBLE, VACANT
    initial = Counter()
    for path in chart.charge_paths:
        stocks[path[-1]] = 1
        charge = (*reversed(path), DONOR)
        for a, b in zip(charge, charge[1:]):
            initial[edge(a, b)] += 1 if a < b else -1
    # Add one independently prepared charge-free circulation on the first open face.
    pulse = Counter()
    for a, b in sides(rings[0]):
        pulse[edge(a, b)] += 3 if a < b else -3
    shift = ElectricField(edges, pulse, faces=rings)
    require(not any(shift.divergence().values()), "Incoming loop carries charge")
    for _ in range(4):
        shift.step(STEP)
    def word(field):
        return tuple(field.read(*seam) for seam in edges) + tuple(field._magnetic[r] for r in rings)

    expected = word(shift)
    difference = {}
    densities = []
    field_counts = []
    for on in (False, True):
        base = ElectricField(edges, {e: initial[e] + int(on)*pulse[e] for e in edges}, faces=rings)
        require(base.divergence() == {p: CHARGE_THIRDS[t] for p, t in stocks.items()}, "Unbalanced birth input")
        limbs = []
        for ref in (0, 1):
            for branch in repair_terms(VACANT, DOUBLE, base.read(HOME, DONOR)):
                field = deepcopy(base)
                labels = stocks.copy()
                labels[route[-1]] = 1 + ref
                field.apply_term(HOME, DONOR, branch)
                labels[HOME], labels[DONOR] = branch.left, branch.right
                field.step(STEP)
                for a, b in zip(route, route[1:]):
                    move = swap_term(labels[a], labels[b], field.read(a, b))
                    field.apply_term(a, b, move)
                    labels[a], labels[b] = move.left, move.right
                for _ in range(3):
                    field.step(STEP)
                require(field.divergence() == {p: CHARGE_THIRDS[x] for p, x in labels.items()},
                        "Matched driven preparation lost its charge budget")
                final = word(field)
                key = (ref, branch.left, branch.collar)
                if on:
                    require(all(v-u == e for u, v, e in zip(difference[key], final, expected, strict=True)),
                            "Different material or coherent branches received different field translations")
                else:
                    difference[key] = final
                limbs.append((tuple(labels[p] for p in sites), ref, branch.collar, final, branch.amplitude / sp.sqrt(2)))
        require(len(limbs) == 8, "An incident field trial dropped a collar, birth sign or reference branch")
        field_counts.append(len({field for _, _, _, field, _ in limbs}))
        densities.append((reduced_matter(limbs), reduced_matter(limbs, copy_reference=True)))
    require(densities[0] == densities[1], "Incident wave changed a material/reference density matrix")
    landed = sites.index(route[-2])
    plus, copied = [color_reference_probability(rho, landed) for rho in densities[1]]
    require(plus == 1 and copied == sp.Rational(1, 2), "Reference interferometer lost its phase sensitivity")
    return {"symbolic_branch_counts_over_49_stock_pairs": symbolic_currents(),
            "material_route": list(route), "color_reference_observer": route[-2], "free_steps": 4,
            "initial_pulse_face": list(rings[0]), "final_shift_nonzero_words": sum(v != 0 for v in expected),
            "histories_per_preparation": len(limbs), "distinct_final_field_words_off_and_on": field_counts,
            "color_reference_plus_probability": str(plus), "after_unread_reference_copy": str(copied)}
