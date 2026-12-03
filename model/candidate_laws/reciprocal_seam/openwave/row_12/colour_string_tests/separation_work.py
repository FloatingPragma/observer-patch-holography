"""Commission the existing load/exchange meter on dated Level 202 colour endpoint copies."""

import argparse
from collections import deque
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ....particles.colour_binding import KAPPA
from ..blind_endpoint_selection import GEOMETRY, REGISTRY, RUN
from ..blind_winding import ARCHIVE, Chart

HERE = Path(__file__).resolve().parent
WITNESS = "20fbe1d3833b8bd12835bb3f0d801e6fd49114bf82857598b33a99e9452e93a1"
SHOTS = 65536
SEED = 2026120351


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def survey(adj, start):
    routes = {start: [start]}
    queue = deque([start])
    while queue:
        current = queue.popleft()
        for peer in sorted(adj[current]):
            if peer not in routes:
                routes[peer] = [*routes[current], peer]
                queue.append(peer)
    return routes


def geometry(archive):
    raw = (HERE.parent / "winding-colour-readout.json").read_bytes()
    w = json.loads(raw)
    require(
        digest(raw) == WITNESS and w["native_manifest_sha256"] == REGISTRY,
        "Wrong transferred/retained stock witness",
    )
    manifest = json.loads((archive / "manifest.json").read_bytes())
    chart = Chart(archive, REGISTRY)
    electrodes = w["observers"]
    owners = [electrodes[k] for k in ("stationary", "home", "donor")]
    mouths = {}
    registered_inputs = {}
    for name, width in (("rows.u8", 48), ("ports.u8", 3), ("electric.i8", 8)):
        path = archive / "material" / name
        pinned = manifest["files"][f"{RUN}/material/{name}"]
        require(
            path.stat().st_size == width * manifest["owners"] == pinned["bytes"],
            "Mismatched original row layout",
        )
        registered_inputs[name] = pinned["sha256"]
        with path.open("rb") as stream:
            for owner in owners:
                stream.seek(width * owner)
                raw_row = stream.read(width)
                mouths[owner, name] = (
                    list(raw_row)
                    if name != "electric.i8"
                    else [int(v) for v in np.frombuffer(raw_row, dtype="i1")]
                )
    require(
        [mouths[row, "electric.i8"][6] for row in owners] == [1, 0, 1],
        "Wrong incoming reference",
    )
    require(
        mouths[owners[0], "electric.i8"][7] == -128,
        "Stationary stock is booked elsewhere",
    )
    compact = gzip.decompress(
        (HERE.parent / "submission_preparation/source/compact-cells.json.gz").read_bytes()
    )
    require(digest(compact) == GEOMETRY, "Native icosahedron differs")
    internal = json.loads(compact)["internal"]
    edges = [(12 * i + a, 12 * i + b) for i in range(3) for a, b in internal]
    contacts = []
    for i, row in enumerate(owners):
        for slot in range(3):
            peer, back = chart.follow(row, slot)
            if peer not in owners or owners.index(peer) <= i:
                continue
            j = owners.index(peer)
            p, q = mouths[row, "ports.u8"][slot], mouths[peer, "ports.u8"][back]
            require(
                mouths[row, "rows.u8"][7] & (1 << slot)
                and mouths[peer, "rows.u8"][7] & (1 << back),
                "Unenrolled chamber edge",
            )
            edges.append((12 * i + p, 12 * j + q))
            contacts.append(
                dict(owner=row, slot=slot, peer=peer, back=back, mouths=[p, q])
            )
    p, q = electrodes["adjacent_mouths_home_stationary"]
    home, donor = electrodes["booked_mouths_home_donor"]
    bridge = (q, 12 + p)
    booked = (12 + home, 24 + donor)
    require(
        edges[-2:] == [bridge, booked], "Physical mouths do not join the three owners"
    )
    require(len(edges) == 92 and len(set(edges)) == 92, "Unexpected chamber edges")
    adj = [set() for _ in range(36)]
    matrix = np.zeros((36, 36), dtype=int)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
        matrix[a, b] = matrix[b, a] = 1
    routes = survey(adj, q)
    distance = shortest_path(matrix, directed=False, unweighted=True)
    require(
        all(len(path) - 1 == distance[q, end] for end, path in routes.items()),
        "Edge flood and independent shortest tour disagree",
    )
    target = min(range(24, 36), key=lambda end: (-distance[q, end], end))
    path = routes[target]
    require(
        bridge == tuple(path[:2]) and all(v in path for v in booked),
        "Route misses the booked delivery",
    )
    return owners, edges, adj, path, routes, contacts, booked, registered_inputs


def colour_densities():
    """Exact permutation means cross-checked in the unsymmetrized colour tensor."""
    densities, odds, swap_operators = {}, {}, {}
    for n in (2, 3):
        words = list(product(range(3), repeat=n))
        size = len(words)
        eye = np.eye(size)
        swaps = {}
        for i, j in combinations(range(n), 2):
            operator = np.zeros_like(eye)
            for k, word in enumerate(words):
                permuted = list(word)
                permuted[i], permuted[j] = permuted[j], permuted[i]
                operator[words.index(tuple(permuted)), k] = 1
            swaps[i, j] = operator
        swap_operators[n] = swaps
        if n == 2:
            rg, gr = eye[words.index((0, 1))], eye[words.index((1, 0))]
            densities.update(
                odd=np.outer(rg - gr, rg - gr) / 2,
                even=np.outer(rg + gr, rg + gr) / 2,
                independent=eye / 9,
            )
        else:
            # Factors: fixed colour A, fixed colour B, travelling fundamental.
            anti_fixed = (eye - swaps[0, 1]) / 2
            epsilon = np.array(
                [
                    0
                    if len(set(word)) != 3
                    else (-1) ** sum(x > y for x, y in combinations(word, 2))
                    for word in words
                ]
            )
            singlet = np.outer(epsilon, epsilon) / 6
            octet = anti_fixed - singlet
            require(
                np.allclose(octet @ octet, octet) and np.isclose(np.trace(octet), 8),
                "Conjugate pair projector failed",
            )
            # Projecting to fixed occupations gives the same cross-bond meter for
            # every normalized octet vector, including an anisotropic octet.
            for ij in ((0, 2), (1, 2)):
                bond = (eye - swaps[ij]) / 2
                require(
                    np.allclose(octet @ bond @ octet, octet / 4)
                    and np.allclose(singlet @ bond @ singlet, singlet),
                    "Fixed-pair sector energy is not scalar",
                )
            densities.update(singlet=singlet, octet=octet / 8)
    for name, rho in densities.items():
        n = 2 if len(rho) == 9 else 3
        require(
            np.allclose(rho, rho.T)
            and np.min(np.linalg.eigvalsh(rho)) > -1e-12
            and np.isclose(np.trace(rho), 1),
            "Unphysical reference",
        )
        odds[name] = {}
        for key, swap in swap_operators[n].items():
            value = float(np.trace(rho @ (np.eye(len(rho)) - swap) / 2))
            rational = Fraction(value).limit_denominator(24)
            require(abs(float(rational) - value) < 1e-12, "Unexpected sector fraction")
            odds[name][key] = rational
    require(
        [odds[k][0, 1] for k in ("odd", "even", "independent")]
        == [1, 0, Fraction(1, 3)],
        "Triplet calibrations failed",
    )
    require(
        all(odds["singlet"][pair] == 1 for pair in swap_operators[3]),
        "Singlet calibration failed",
    )
    require(
        odds["octet"] == {(0, 1): 1, (0, 2): Fraction(1, 4), (1, 2): Fraction(1, 4)},
        "Octet calibration failed",
    )
    for ana, ref, n in (("odd", "even", 2), ("singlet", "octet", 3)):
        for site in range(n):
            ana_view = np.moveaxis(
                densities[ana].reshape([3] * (2 * n)), [site, n + site], [0, n]
            ).reshape(3, -1, 3, 3 ** (n - 1))
            ref_view = np.moveaxis(
                densities[ref].reshape([3] * (2 * n)), [site, n + site], [0, n]
            ).reshape(3, -1, 3, 3 ** (n - 1))
            require(
                np.allclose(
                    np.trace(ana_view, axis1=1, axis2=3),
                    np.trace(ref_view, axis1=1, axis2=3),
                ),
                "Individual colour reader distinguishes matched inputs",
            )
    return odds


def move(stock, edges, ledger, left, right):
    i = edges.index(tuple(sorted((left, right))))
    side = 1 if left < right else -1
    out = swap_term(stock[left], stock[right], side * ledger[i])
    require(
        out.amplitude == 1
        and out.collar is None
        and out.left == stock[right]
        and out.right == stock[left],
        "Booked term did not carry both labels",
    )
    ledger[i] = side * out.flux
    stock[left], stock[right] = out.left, out.right


def read_stop(edges, stock, factors, prior, rng):
    occupied = {i for i, v in enumerate(stock) if v}
    colour_i = {site: k for k, site in enumerate(factors)}
    probabilities, contrasts = [], []
    for a, b in edges:
        both = a in occupied and b in occupied
        contrast = int((a in occupied) != (b in occupied))
        contrasts.append(contrast)
        if a in colour_i and b in colour_i:
            p = prior[tuple(sorted((colour_i[a], colour_i[b])))]
        elif contrast or (both and stock[a] != stock[b]):
            p = Fraction(1, 2)
        else:
            p = Fraction(0)
        probabilities.append(p)
    mean = KAPPA * sum(contrasts) + sum(probabilities)
    clicks = rng.binomial(SHOTS, list(map(float, probabilities))).tolist()
    measured = KAPPA * sum(contrasts) + sum(clicks) / SHOTS
    return dict(
        load_contrast_sum=sum(contrasts),
        exact_mean=str(mean),
        observed_mean=round(measured, 8),
        odd_counts_by_edge=clicks,
        variable_seams=sum(0 < p < 1 for p in probabilities),
    )


def run(archive):
    owners, edges, adj, path, routes, contacts, booked, originals = geometry(archive)
    priors = colour_densities()
    # Each term within the selected colour codes, including its coherent phase,
    # survives ordinary primary release when all stocks are vacant or single.
    for left, right in product(range(6), repeat=2):
        for flux in (-3, 0, 3):
            (quiet,) = repair_terms(left, right, flux)
            require(
                (quiet.left, quiet.right, quiet.amplitude, quiet.collar, quiet.flux)
                == (left, right, 1, None, flux),
                "Release acts on the prepared matter sector",
            )
    rng = np.random.default_rng(SEED)
    fixed = path[0]
    fixed_second = min(p for p in adj[fixed] if p < 12)
    lower = min(
        p for p in range(12) if p not in (fixed, fixed_second) and p not in adj[fixed]
    )
    home, donor = booked
    outputs, complete = {}, {}
    for arm, probabilities in priors.items():
        conjugate = arm in ("singlet", "octet")
        fixed_sites = [fixed, fixed_second] if conjugate else [fixed]
        stock = [0] * 36
        # Charge representatives are computational placeholders for the identical
        # charge of every colour word in the coherent/incoherent preparation.
        for site in fixed_sites:
            stock[site] = 1
        stock[home], stock[donor] = 4, 1
        if conjugate:
            stock[lower] = 5
            require(
                sum(CHARGE_THIRDS[v] for v in stock[:12]) == -1,
                "Fixed conjugate endpoint has wrong charge",
            )
        before_birth, ledger = stock[:], [0] * len(edges)
        move(stock, edges, ledger, home, donor)
        require(
            (stock[home], stock[donor], ledger[edges.index(booked)]) == (1, 4, 1),
            "Original transfer sign failed",
        )
        delivered, opening = stock[:], ledger[:]
        for a, b in zip(
            reversed(path[1 : path.index(home) + 1]),
            reversed(path[1 : path.index(home)]),
        ):
            move(stock, edges, ledger, a, b)
        first_stock, first_flux = stock[:], ledger[:]
        route = path[1:] + list(reversed(path[1:-1]))
        records = []
        for k, mobile in enumerate(route):
            if k:
                move(stock, edges, ledger, route[k - 1], mobile)
            require(stock[mobile] == 1, "Lost delivered stock")
            require(
                all(
                    repair_terms(stock[a], stock[b], ledger[i])[0].left == stock[a]
                    and len(repair_terms(stock[a], stock[b], ledger[i])) == 1
                    and repair_terms(stock[a], stock[b], ledger[i])[0].flux == ledger[i]
                    for i, (a, b) in enumerate(edges)
                ),
                "Ordinary repair disturbed pinned occupation",
            )
            measure = read_stop(
                edges, stock, [*fixed_sites, mobile], probabilities, rng
            )
            records.append(
                dict(
                    moving_site=mobile,
                    distance_contacts=len(routes[mobile]) - 1,
                    charge_change_thirds_by_edge=ledger[:],
                    **measure,
                )
            )
        require(
            (stock, ledger) == (first_stock, first_flux),
            "Full inverse failed to restore all field and stock records",
        )
        for a, b in zip(path[1 : path.index(home)], path[2 : path.index(home) + 1]):
            move(stock, edges, ledger, a, b)
        require(
            (stock, ledger) == (delivered, opening),
            "Return to archived forward setup failed",
        )
        move(stock, edges, ledger, home, donor)
        require(stock == before_birth and not any(ledger), "Original inverse failed")
        outputs[arm] = records

        # Use the independently surveyed route to every aperture on the far side of the first gateway.
        predictions = []
        for target in range(12, 36):
            sample, fields = first_stock[:], first_flux[:]
            itinerary = routes[target][1:]
            for a, b in zip(itinerary, itinerary[1:]):
                move(sample, edges, fields, a, b)
            observed = read_stop(
                edges, sample, [*fixed_sites, target], probabilities, rng
            )
            predictions.append(
                dict(
                    site=target,
                    distance_contacts=len(itinerary),
                    exact_mean=observed["exact_mean"],
                )
            )
        complete[arm] = predictions

    settings = len(outputs) * len(route)
    # Independent fresh binomial banks for all nondeterministic seam observables.
    confidence = []
    for i, mobile in enumerate(route):
        row = {"distance_contacts": len(routes[mobile]) - 1, "site": mobile}
        for ana, ref in (("odd", "even"), ("singlet", "octet")):
            a, b = outputs[ana][i], outputs[ref][i]
            require(
                a["load_contrast_sum"] == b["load_contrast_sum"]
                and a["charge_change_thirds_by_edge"]
                == b["charge_change_thirds_by_edge"],
                "Matched sectors diverged electrically",
            )
            delta = Fraction(a["exact_mean"]) - Fraction(b["exact_mean"])
            adjacent = mobile in adj[fixed]
            expected = (
                (Fraction(1) if ana == "odd" else Fraction(3, 4)) if adjacent else 0
            )
            require(
                delta == expected,
                "Contact-only prediction failed on held-out separation",
            )
            measured = a["observed_mean"] - b["observed_mean"]
            # Bound simultaneous error on all forward/return contrasts directly.
            radius = sqrt(
                (a["variable_seams"] + b["variable_seams"])
                * log(2 * len(route) * 2 / 0.01)
                / (2 * SHOTS)
            )
            require(
                abs(measured - float(delta)) <= radius,
                "Detector contrast outside simultaneous predicted interval",
            )
            row[f"{ana}_minus_{ref}"] = {
                "exact": str(delta),
                "observed": round(measured, 8),
                "simultaneous_99_radius": round(radius, 8),
            }
        confidence.append(row)
    for a, b, amplitude in (
        ("odd", "even", Fraction(1)),
        ("singlet", "octet", Fraction(3, 4)),
    ):
        for ra, rb in zip(complete[a], complete[b], strict=True):
            require(
                Fraction(ra["exact_mean"]) - Fraction(rb["exact_mean"])
                == (amplitude if ra["distance_contacts"] == 1 else 0),
                "Alternate aperture failed",
            )
    separation_steps = []
    # For two profile changes, summing the simultaneously bounded point uncertainties
    # is conservative, including comparisons sharing the contact reference.
    for idx, measurement in enumerate(confidence[1:], start=1):
        opening = confidence[0]
        steps = {}
        for key in ("odd_minus_even", "singlet_minus_octet"):
            start, finish = opening[key], measurement[key]
            steps[key] = {
                "exact": str(Fraction(finish["exact"]) - Fraction(start["exact"])),
                "observed": round(finish["observed"] - start["observed"], 8),
                "simultaneous_99_radius": round(
                    finish["simultaneous_99_radius"]
                    + start["simultaneous_99_radius"]
                    + 2e-8,
                    8,
                ),
            }
        separation_steps.append(
            dict(
                trajectory_stop=idx,
                distance_contacts=measurement["distance_contacts"],
                changes_since_first_contact=steps,
            )
        )
    return dict(
        schema="oph.ow12.material-separation-work.v1",
        run=RUN,
        release="20261203-electric-seams-v1",
        native_manifest_sha256=REGISTRY,
        winding_readout_sha256=WITNESS,
        native_local_geometry_sha256=GEOMETRY,
        original_material_input_sha256=originals,
        owners_stationary_home_donor=owners,
        native_contacts=contacts,
        primitive_site_encoding="12*owner_index+port",
        edges=edges,
        original_booked_home_donor_sites=list(booked),
        fixed_colour_sites_conjugate=[fixed, fixed_second],
        fixed_lower_site_conjugate=lower,
        protocol="Close the exterior of three native cells. Compare the authenticated material step with controlled forward and inverse full exchanges to the smallest-index most distant port of the donor along a shortest surveyed route. Distances 1–3 are near-contact readings; distances 4 through the end are withheld from the contact prediction. Repeat the exact comparison on every home and donor port.",
        material_observable="Eight times the local squared load difference plus the antisymmetric exchange probability summed on the 92 chamber links, in the established vacancy-referenced meter units. Each destructive local read uses a fresh preparation.",
        shot_count_per_edge=SHOTS,
        independent_seed=SEED,
        settings_with_independent_meter_banks=settings,
        surveyed_route=path,
        work_contrasts=confidence,
        separating_work_differences=separation_steps,
        profiles=outputs,
        all_destination_exact_means=complete,
        exact_mean_work="Subtract the mean at the initial separation from the final mean on the same sector. The singlet-minus-octet separation increment from contact to each of the six greater distances is -3/4; odd-minus-even is -1. Both contrasts across any two noncontact separations are zero.",
        constrained_colour_energy="At fixed occupations with the two stationary colours constrained to the anti-triplet, the compressed cross-bond odd projector is 1 in the singlet and 1/4 times the identity on all eight octet vectors. Thus all allowed pure octet polarizations have the reported pinned-occupation mean. Releasing the positions into an interacting field ensemble is a different minimization.",
        scope="Stationary spectator and donor delivery use the archived native mouths. Staging, vacancy interior, common colour frame, selective pair sectors, and subsequent exchanges are commissioned. The triplet/conjugate comparator adds a fixed colour and lower weak stock at the spectator. Quiet primary repairs preserve these preparations at any finite release prefix before further swaps; this tests no thermal or controller-relaxed ground state. The meter difference is the mean change in the material apparatus, not a measured physical battery, total matter-plus-field work or string tension in GeV/fm. Distance counts primitive closed-chamber contacts, not calibrated proper length.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = run(args.archive)
    raw = json.dumps(receipt, indent=2) + "\n"
    output = HERE / "separation-work.json"
    if args.verify:
        require(raw == output.read_text(), "Separation receipt changed")
    else:
        output.write_text(raw)
    print(
        "Contact distances", [r["distance_contacts"] for r in receipt["work_contrasts"]]
    )
    print(
        "Conjugate contrasts",
        [r["singlet_minus_octet"]["exact"] for r in receipt["work_contrasts"]],
    )
