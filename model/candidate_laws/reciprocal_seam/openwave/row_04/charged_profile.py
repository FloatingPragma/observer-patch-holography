"""Compare a charge-heralded single across the later equal-load contacts of a Level 202 camera."""
import argparse
from collections import Counter
from fractions import Fraction
import json

import sympy as sp

from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP
from ...electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms, swap_term
from ...engine import observer_journal
from ..receipts import matches
from .local_visibility import HALO_SHA256, aperture, camera_records
from .persistence_source import field_branches, observer_ports, prepare
from .phase_domain import APERTURE_SHA256, HERE, require
from .recovery_meter import balanced_field
from .released_phase import Limb


def calibrate():
    """Translate the electric swap into a two-path amplitude and compare both possible returns."""
    labels = [i for i, (load, charge) in enumerate(zip(LOADS, CHARGE_THIRDS, strict=True))
              if (load, charge) == (1, -3)]
    require(labels == [WEAK_DOWN], "The detector does not resolve a one-dimensional stock code")
    basis = [(WEAK_DOWN, WEAK_UP, 0), (WEAK_UP, WEAK_DOWN, 3)]
    exchange = sp.zeros(2)
    for j, word in enumerate(basis):
        term = swap_term(*word)
        exchange[basis.index((term.left, term.right, term.flux)), j] = term.amplitude
        quiet, = repair_terms(*word)
        require((quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (*word, 1),
                "The native quiet contact changes the sharp stock or field")
    half = (sp.eye(2) + sp.I * exchange) / sp.sqrt(2)
    require(half.H * half == sp.eye(2) and half**2 == sp.I * exchange, "Invalid coherent exchange")
    incoming = sp.diag(1, 0)
    split = half * incoming * half.H
    unread = sp.diag(split[0, 0], split[1, 1])
    p = [(half.H * rho * half)[0, 0] for rho in (split, unread)]
    require(list(split.diagonal()) == [sp.Rational(1, 2)] * 2 and p == [1, sp.Rational(1, 2)],
            "The coherent return or which-owner comparison failed")
    return {"stock_labels_with_load_one_and_minus_unit": labels, "full_swap_field_basis": basis,
            "half_swap_charge_odds": ["1/2", "1/2"],
            "return_after_half_swap_intact_unread": list(map(str, p))}


def branch_routes(source, later):
    """Expand the coherent half exchanges. Every gateway occurs at most once on this menu."""
    paths = [(source, Fraction(1), ())]
    rigid = source
    for a, b in later:
        if rigid in (a, b):
            rigid = b if rigid == a else a
        after = []
        for owner, weight, route in paths:
            if owner in (a, b):
                peer = b if owner == a else a
                after.append((owner, weight / 2, route))
                after.append((peer, weight / 2, route + ((owner, peer),)))
            else:
                after.append((owner, weight, route))
        paths = after
    require(sum(w for _, w, _ in paths) == 1, "A sharp alternative was lost")
    # Sorting transported edges forgets their order. Distinct signed currents are distinct
    # pointer words even when two histories terminate at the same owner.
    words = {tuple(sorted(route)) for _, _, route in paths}
    require(len(words) == len(paths), "Coherent histories have the same final electric word")
    return paths, rigid


def confirm_pointers(chart, limb, herald, owner, route, references, receipt_versions):
    """Read terminal loads and fluxes, including one source-free update after the material menu."""
    field = ElectricField(chart.edges, {edge: limb.field.read(*edge) for edge in chart.edges},
                          faces=chart.faces)
    material = {p: (WEAK_UP if value == 0 else value) for p, value in limb.stocks.items()}
    require(material[herald] == WEAK_DOWN, "Missing charged herald")
    charged = herald
    for a, b in route:
        require(charged == a and b not in references, "Route does not carry the marked stock")
        require((material[a], material[b]) == (WEAK_DOWN, WEAK_UP), "Wrong live incoming stocks")
        term = swap_term(material[a], material[b], field.read(a, b))
        field.apply_term(a, b, term)
        material[a], material[b] = term.left, term.right
        charged = b
    require(charged == owner, "Charged stock failed to reach the predicted station")
    field.step()
    div = field.divergence()
    require({p: q for p, q in div.items() if q} == {owner: -3, **dict.fromkeys(references, 1)},
            "A terminal site flux failed the independently calibrated charge comparison")
    selected = [p for p, label in material.items() if LOADS[label] == 1 and div.get(p, 0) == -3]
    require(selected == [owner] and field.enclosed((owner,)) == -3 and owner in receipt_versions,
            "Location reader failed to resolve the load-one stock")
    return receipt_versions[owner]


def report():
    calibration = calibrate()
    camera = camera_records(halo=True)
    chart = aperture(halo=True)
    inner = camera_records()
    sources = [(a, b) for a, b, rank, word, _, _ in inner["gateways"] if word >> 4 == 1]
    gates = sorted((rank, a, b) for (a, b), (rank, x, y, _) in chart.gateways.items() if x == y == 5)
    require(len({(rank, p) for rank, a, b in gates for p in (a, b)}) == 2 * len(gates),
            "Overlapping same-rank bookings")
    ports, home = observer_ports(chart, camera)
    journal = observer_journal(ports, [1] * len(ports), home)
    versions = {chart.sites[home]: 0}
    for version in journal["versions"]:
        for batch in version["deliveries"]:
            for i, flag in batch["readings"]:
                require(flag == 1 and chart.sites[i] not in versions, "Invalid reporting route")
                versions[chart.sites[i]] = version["version"]

    exclusions = {p for _, a, b in gates for p in (a, b)} | {p for edge in sources for p in edge}
    refs = sorted(set(versions) - exclusions, key=lambda p: (versions[p], p))[:3]
    require(len(refs) == 3, "Cannot isolate three disjoint charge compensators")
    return {"calibration": calibration, "release": "20261203-electric-seams-v1",
            "run": camera["run"], "manifest_sha256": camera["manifest_sha256"],
            "inner_sha256": APERTURE_SHA256, "halo_sha256": HALO_SHA256,
            "receiver": chart.sites[home], "reached": len(versions),
            "seal_version": journal["seal_version"], "matched_equal_load_gateways": len(gates),
            "births": len(sources), "heralds_per_preparation": 2 * len(sources),
            "nearby_references": profile_rows(chart, sources, gates, versions, []),
            "fixed_references": refs,
            "off_menu_references": profile_rows(chart, sources, gates, versions, refs)}


def fixed_birth(chart, source, references):
    """Charge-balance each source with the same three off-menu stations before the strict write."""
    a, b = source
    _, first, second, archived_flux_change = chart.gateways[source]
    inputs = SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3]
    stocks = dict.fromkeys(chart.sites, WEAK_UP)
    stocks[a], stocks[b] = inputs
    for p in references:
        stocks[p] = 1
    flux = balanced_field(chart, stocks, (a, b, *references))
    incoming = ElectricField(chart.edges, flux, faces=chart.faces)
    charges = incoming.divergence()
    require(all(charges.get(p, 0) == CHARGE_THIRDS[stock] for p, stock in stocks.items()),
            "Reference and source charges were not independently balanced")
    terms = repair_terms(*inputs, incoming.read(a, b))
    require(archived_flux_change in {t.flux - t.prior_flux for t in terms}, "Wrong strict source")
    limbs = []
    for t in terms:
        live = stocks.copy()
        live[a], live[b] = t.left, t.right
        field = ElectricField(chart.edges, flux, faces=chart.faces)
        field.apply_term(a, b, t)
        limbs.append(Limb(live, field, t.amplitude, t.collar, t.left))
    return limbs


def profile_rows(chart, sources, gates, versions, references):
    rows = []
    for source in sorted(sources):
        limbs = fixed_birth(chart, source, references) if references else prepare(chart, source, None)
        weights = Counter()
        for limb in limbs:
            weights[limb.left_at_birth] += limb.amplitude**2
        require(weights == {WEAK_UP: Fraction(1, 2), WEAK_DOWN: Fraction(1, 2)}, "Failed herald")
        for limb in field_branches(limbs).values():
            a, b = source
            herald = a if limb.stocks[a] == WEAK_DOWN else b
            refs = sorted(p for p, label in limb.stocks.items() if CHARGE_THIRDS[label] == 1)
            require(len(refs) == 3, "Wrong calibrated colour references")
            # On these commissioned copies, each other vacant spectator is replaced with
            # a neutral weak single. This adds load and leaves the calibrated field unchanged.
            # Colour references are outside the two-weak-single intervention block.
            rank = chart.gateways[source][0]
            later = [(p, q) for k, p, q in gates if k > rank and p not in refs and q not in refs]
            paths, rigid = branch_routes(herald, later)
            distribution = Counter()
            for site, weight, route in paths:
                confirm_pointers(chart, limb, herald, site, route, refs, versions)
                distribution[site] += weight
            require(herald in distribution and rigid in distribution, "Unverified endpoint")
            rows.append({"source": list(source), "source_rank": rank, "herald": herald,
                         "herald_probability": "1/2", "colour_references": refs,
                         "native_and_unread_quiet": herald, "rigid_exchange": rigid,
                         "half_exchange": [[p, str(w), versions[p]] for p, w in sorted(distribution.items())],
                         "half_paths": len(paths), "best_one_owner": str(max(distribution.values()))})
    return {
            "rigid_moved": sum(row["herald"] != row["rigid_exchange"] for row in rows),
            "best_one_owner_counts": dict(sorted(Counter(r["best_one_owner"] for r in rows).items())),
            "support_size_counts": dict(sorted(Counter(str(len(r["half_exchange"])) for r in rows).items())),
            "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "charged-profile.json", result), "Sharp charged profile receipt differs")
        print("Verified charge, load, coherent return and terminal address distributions for every herald.")
    else:
        print(json.dumps(result, indent=2))
