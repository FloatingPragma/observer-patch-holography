"""Test family-energy degeneracy and an equal-strength three-mouth probe on one native cell."""
import argparse
import hashlib
import json
from itertools import combinations, product
from pathlib import Path

import sympy as sp

from model.executable_model import carrier
from model.candidate_laws.reciprocal_seam.coupled.gauge.pointed_chart import proper_actions
from .work_spectrum import LEPTONS

HERE = Path(__file__).resolve().parent
MOUTH_PIN = "8b5d5f4de59faa63cf13df56eb504d4cfe29d5d4247fe4679a9bc9e7a65aaaca"


def rotation_orbits(group, elements, unordered=False):
    remaining = set(elements)
    result = []
    while remaining:
        item = min(remaining)
        orbit = {tuple(g[i] for i in item) for g in group}
        if unordered:
            orbit = {tuple(sorted(indices)) for indices in orbit}
        remaining.difference_update(orbit)
        result.append(sorted(orbit))
    return result


def spacing_ratios(levels):
    if len(levels) != 3:
        return []
    lo, mid, hi = sorted(levels, key=float)
    # Either orientation of a common affine calibration is allowed.
    return [sp.simplify((hi - lo) / gap) for gap in (mid - lo, hi - mid)]


def gram_levels(gram, field_generator):
    x = sp.Symbol("x")
    polynomial = gram.charpoly(x).as_expr()
    _, factors = sp.factor_list(polynomial, x, extension=field_generator)
    levels = {}
    for factor, multiplicity in factors:
        for root, repetitions in sp.roots(factor, x).items():
            levels[sp.simplify(root)] = int(repetitions * multiplicity)
    if sum(levels.values()) != gram.rows:
        raise ValueError("Incomplete exact Gram spectrum")
    return levels


def build(table):
    group = proper_actions(carrier)
    native_edges = carrier.cell().adjacency().toarray()
    if not ((native_edges == 0) | (native_edges == 1)).all():
        raise ValueError("Expected unweighted native port adjacency")
    adjacency = sp.Matrix(native_edges.astype(int))
    if len(group) != 60 or any(adjacency.extract(g, g) != adjacency for g in group):
        raise ValueError("Native proper rotations failed to preserve the wired cell")
    identity = sp.eye(12)
    ordered = rotation_orbits(group, product(range(12), repeat=2))
    powers = [identity, adjacency, adjacency**2, adjacency**3]
    # Four ordered-pair orbits give four free entries in an invariant matrix.
    # Four independent invariant powers therefore span the whole commutant.
    if len(ordered) != 4 or sp.Matrix.hstack(*(p.reshape(144, 1) for p in powers)).rank() != 4:
        raise ValueError("Native equivariant operator space changed")
    r = sp.sqrt(5)
    projector = (adjacency - 5 * identity) * (adjacency + identity) * (adjacency + r * identity)
    projector /= (r - 5) * (r + 1) * (2 * r)
    simplify_entries = {v: sp.simplify(v) for v in set(projector)}
    projector = projector.applyfunc(simplify_entries.__getitem__)
    if (projector**2 != projector or projector.trace() != 3 or
            (adjacency * projector - r * projector).applyfunc(sp.simplify) != sp.zeros(12)):
        raise ValueError("Least nonuniform native band no longer has the declared projector")
    triples = rotation_orbits(group, combinations(range(12), 3), unordered=True)
    classes = []
    for orbit in triples:
        mouths = orbit[0]
        # In a band basis U, the restricted probe is U* D U. Its spectrum
        # equals that of the three-mouth Gram matrix, including nullities.
        gram = projector.extract(mouths, mouths)
        eigen = gram_levels(gram, r)
        frame_ids = [i for i, ports in enumerate(table["material_ports_by_slot"])
                     if tuple(sorted(ports)) in orbit]
        ratios = spacing_ratios(eigen)
        classes.append({
            "representative_ports": mouths, "triples_in_rotation_orbit": len(orbit),
            "registered_frame_ids": frame_ids,
            "dimensionless_response_levels": [
                {"value": str(v), "multiplicity": int(eigen[v])} for v in sorted(eigen, key=float)],
            "spacing_ratios_allowing_either_calibration_sign": [str(x) for x in ratios],
        })
    if sum(c["triples_in_rotation_orbit"] for c in classes) != 220:
        raise ValueError("Missing three-port set")
    def endpoint_values(name):
        mass, error = (sp.Rational(x) for x in LEPTONS[name])
        return [mass - error, mass + error]
    ratios = [(t-e)/(m-e) for e, m, t in product(*(endpoint_values(k) for k in LEPTONS))]
    bounds = (min(ratios), max(ratios))
    max_probe = max(sp.sympify(v) for c in classes for v in c["spacing_ratios_allowing_either_calibration_sign"])
    if not max_probe < bounds[0]:
        raise ValueError("The three-mouth spacing exclusion no longer follows")
    return {
        "carrier": "one registered 12-port cell, 30 seams",
        "proper_rotations": len(group),
        "ordered_port_pair_orbit_sizes": sorted(len(o) for o in ordered),
        "band_rank": int(projector.trace()), "adjacency_on_band": str(r),
        "isotropic_operator_on_band": "scalar",
        "probe": "Project the sum of the three equal, diagonal mouth occupancies onto the selected band.",
        "material_ports_sha256": MOUTH_PIN,
        "registered_mouths_by_slot": table["material_ports_by_slot"],
        "all_possible_three_mouths": classes,
        "max_nondegenerate_ratio_over_all_triples": str(max_probe),
        "max_nondegenerate_ratio_decimal": float(max_probe),
        "pdg_spacing_ratio_interval": [float(b) for b in bounds],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(carrier.__file__).resolve().parents[3] / 'large-defect-collider/docs/LSS/data/material-ports.json'
    parser.add_argument("--mouth-table", type=Path, default=default)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    raw = args.mouth_table.read_bytes()
    if hashlib.sha256(raw).hexdigest() != MOUTH_PIN:
        raise ValueError("Material-port release digest mismatch")
    encoded = json.dumps(build(json.loads(raw)), indent=2) + "\n"
    if args.verify:
        if (HERE / "family-band.json").read_text() != encoded:
            raise SystemExit("Family-band receipt differs")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
