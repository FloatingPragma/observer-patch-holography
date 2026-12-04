"""Joint sharp contact outcomes and all-time magnetic visibility on the released camera."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ...electric import CHARGE_THIRDS, repair_terms, SHARP_STOCKS
from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, enrolled_hexagons


HERE = Path(__file__).resolve().parent
PROJECTED_SHA256 = "68f5ecd379da5bf4bc65e632c483506d2be8839cc2f36a9c721d3a79fab33bf0"
FIELD_TICKS = 64
MAGNETIC_BIN = Fraction(1, 2**24)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def contact_outcome(pair):
    """Use one pointer to predict the independently stored readings of both owners."""
    left, right = pair
    require(left[0] < right[0] and left[3] == right[3], "Mismatched contact address or rank")
    donor, vacancy = sorted(pair, key=lambda end: -end[4])
    require((donor[2], vacancy[2]) == (18, 24) and (donor[4], vacancy[4]) == (2, 0),
            "Contact is missing its strict guard or original loads")
    initial = (SHARP_STOCKS[donor[4]], SHARP_STOCKS[vacancy[4]])
    require(tuple(CHARGE_THIRDS[v] for v in initial) == (donor[6], vacancy[6]),
            "Initial signed charges disagree with the source")
    terms = [t for t in repair_terms(*initial) if t.flux == donor[8]]
    require(len(terms) == 2 and sum(t.amplitude**2 for t in terms) == Fraction(1, 2),
            "Unexpected native current or collar weights")
    outcomes = {(t.left, t.right) for t in terms}
    require(len(outcomes) == 1, "The pointer does not select a sharp matter reading")
    stocks, = outcomes
    require(tuple(CHARGE_THIRDS[v] for v in stocks) == (donor[7], vacancy[7])
            and (donor[5], vacancy[5]) == (1, 1) and vacancy[8] == -donor[8],
            "Prediction failed on the settled loads, charges or inverse pointer")
    # Reference charges are (0, -3) on the former double and vacancy respectively.
    return (donor[7], vacancy[7]) == (0, -3)


def aperture_contacts():
    data = gzip.decompress((HERE / "contact-readings.json.gz").read_bytes())
    require(sha256(data).hexdigest() == PROJECTED_SHA256, "Different archive contact projection")
    archive = json.loads(data)
    chart_bytes = (HERE.parent / "row_04/phase-aperture.json").read_bytes()
    require(sha256(chart_bytes).hexdigest() == APERTURE_SHA256, "Different observer aperture")
    chart = json.loads(chart_bytes)
    census = {}
    for run, data in archive["runs"].items():
        contacts = data["contacts"]
        addresses = [end[0] for pair in contacts for end in pair]
        require(len(set(addresses)) == 2 * len(contacts), "Duplicate strict owner in the primary sweep")
        healed = sum(contact_outcome(pair) for pair in contacts)
        census[run] = {"owners": data["owners"], "strict_contacts": len(contacts),
                       "both_relative_charges_restored": healed,
                       "both_relative_charges_persist": len(contacts) - healed,
                       "manifest_sha256": data["manifest_sha256"]}
    large = archive["runs"][chart["run"]]
    require((large["center"], large["radius"], large["manifest_sha256"]) ==
            (chart["center"], chart["radius"], chart["manifest_sha256"]), "Different Level 202 camera")
    strict = {(a, b): (rank, l, r, current) for a, b, rank, l, r, current in chart["gateways"] if l >> 4 == 1}
    recorded = {(a[0], b[0]): (a[3], a[2], b[2], a[8]) for a, b in large["contacts"]}
    require(recorded == strict, "Archive and wiring disagree about the sharp contacts")
    return chart, census


def active_faces(edges):
    neighbors = defaultdict(set)
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    faces = enrolled_hexagons(neighbors)
    indices = {edge: i for i, edge in enumerate(edges)}
    entries = {}
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            entries[i, indices[tuple(sorted((a, b)))]] = 1 if a < b else -1
    return faces, sp.MutableSparseMatrix(len(faces), len(edges), entries)


def grounded_divergence(sites, edges):
    """Omit one redundant Gauss equation in each connected component."""
    neighbors = {site: [] for site in sites}
    for a, b in edges:
        neighbors[a].append(b)
        neighbors[b].append(a)
    roots = set()
    seen = set()
    for site in sites:
        if site in seen:
            continue
        roots.add(site)
        queue = [site]
        seen.add(site)
        while queue:
            for peer in neighbors[queue.pop()]:
                if peer not in seen:
                    seen.add(peer)
                    queue.append(peer)
    index = {site: i for i, site in enumerate(sorted(set(sites) - roots))}
    entries = {(index[site], j): sign for j, (a, b) in enumerate(edges)
               for site, sign in ((a, 1), (b, -1)) if site in index}
    return sp.MutableSparseMatrix(len(index), len(edges), entries), len(roots)


def projected_energies(gram, inputs):
    """Half the squared projected norms, with an exact solve checked on all columns."""
    weights, denominator = gram.to_DM().solve_den(inputs.to_DM(), method="rref")
    weights = weights.to_Matrix()
    denominator = int(denominator)
    require(denominator != 0 and gram * weights == denominator * inputs, "Field projection failed")
    diagonals = (inputs.T * weights).diagonal()
    return [Fraction(int(value), 2 * denominator) for value in diagonals]


def gram_action(couplings, vector):
    result = Counter()
    for i, value in vector.items():
        for j, coupling in couplings[i].items():
            result[j] += value * coupling
    return {i: value for i, value in result.items() if value}


def binned_series(couplings, incident, receiver):
    """Round one signed magnetic meter at ticks 0 through FIELD_TICKS."""
    clicks = [0]
    previous = {}
    current = {i: -value for i, value in incident.items()}
    denominator = 3
    for _ in range(FIELD_TICKS):
        clicks.append(round(Fraction(current.get(receiver, 0), denominator) / MAGNETIC_BIN))
        # B' = (2I-G/9) B - B_previous. Use denominator 3*9**(tick-1).
        action = gram_action(couplings, current)
        following = {i: 18 * current.get(i, 0) - action.get(i, 0) - 81 * previous.get(i, 0)
                     for i in current.keys() | previous.keys() | action.keys()}
        previous, current = current, {i: value for i, value in following.items() if value}
        denominator *= 9
    return clicks


def reading_series(couplings, incident, faces, source):
    """First nonzero magnetic reading on every face, including identically dark faces."""
    distances = dict.fromkeys(incident, 0)
    queue = deque(incident)
    while queue:
        i = queue.popleft()
        for j in couplings[i]:
            if j not in distances:
                distances[j] = distances[i] + 1
                queue.append(j)
    # On a component of dimension m all further powers follow from the first m.
    # Before a receiver's first nonzero G^k Cj, lower powers contribute exactly zero.
    first = {}
    power = incident.copy()
    for k in range(len(distances)):
        for i, coefficient in power.items():
            if i not in first:
                first[i] = (k + 1, Fraction((-1)**(k + 1) * coefficient, 3**(2*k + 1)))
        if len(first) == len(distances):
            break
        power = gram_action(couplings, power)

    remote = [i for i in distances if set(source).isdisjoint(faces[i])]
    # The receiver selection uses only adjacency, distances and address order.
    # A symmetry cancellation at the selected face counts as a dark result.
    probe = None
    if remote:
        i = min(remote, key=lambda index: (-distances[index], faces[index]))
        arrival = first.get(i)
        readings = binned_series(couplings, incident, i)
        probe = {"face": list(faces[i]), "face_distance": distances[i],
                 "first_tick": arrival[0] if arrival else None,
                 "first_magnetic_e": str(arrival[1]) if arrival else "0",
                 "first_resolved_tick": next((n for n, value in enumerate(readings) if value), None),
                 "signed_magnetic_bins": readings}
    return {
        "visible_faces_by_first_tick": {str(tick): count for tick, count in sorted(
            Counter(tick for tick, _ in first.values()).items())},
        "faces_dark_at_every_tick": len(faces) - len(first),
        "reachable_by_adjacency_but_dark": len(distances) - len(first),
        "remote_faces_with_signal": sum(i in first for i in remote),
        "geometric_receiver": probe,
    }


def report():
    chart, census = aperture_contacts()
    edges = [(a, b) for a, b, rank, *_ in chart["gateways"] if rank is not None]
    faces, curl = active_faces(edges)
    strict = [g for g in chart["gateways"] if g[3] >> 4 == 1]
    # One unit entering the double restores that owner's reference charge.
    edge_number = {edge: i for i, edge in enumerate(edges)}
    currents = sp.MutableSparseMatrix(len(edges), len(strict), {})
    for column, (a, b, _, word, _, _) in enumerate(strict):
        currents[edge_number[a, b], column] = 1 if word & 3 == 2 else -1
    curled = curl * currents
    gram = curl * curl.T
    wave_energies = projected_energies(gram, curled)
    sites = [site for site, _ in chart["sites"]]
    divergence, components = grounded_divergence(sites, edges)
    require((divergence * curl.T).is_zero_matrix, "A face boundary changes an enclosed charge")
    coulomb_energies = projected_energies(divergence * divergence.T, divergence * currents)
    couplings = [dict() for _ in faces]
    for i, j, entry in gram.row_list():
        couplings[i][j] = int(entry)
    rows = []
    counts = Counter()
    for i, (a, b, rank, _, _, outward) in enumerate(strict):
        incident = {j: int(v) for j, v in enumerate(curled[:, i]) if v}
        energy = wave_energies[i]
        coulomb = coulomb_energies[i]
        harmonic = Fraction(1, 2) - coulomb - energy
        require(0 <= energy and 0 < coulomb and 0 <= harmonic, "Invalid orthogonal energy split")
        series = reading_series(couplings, incident, faces, (a, b))
        restored = outward != 0
        remote = bool(series["remote_faces_with_signal"])
        counts["with_remote_response_if_restored"] += remote
        counts["archived_restorations_with_remote_response_on_matched_replay"] += restored and remote
        probe = series["geometric_receiver"]
        counts["nominated_receivers_resolved_if_restored"] += bool(probe and probe["first_resolved_tick"])
        counts["archived_restorations_resolved_on_matched_replay"] += bool(
            restored and probe and probe["first_resolved_tick"])
        counts["silent_on_all_faces_if_restored"] += not incident
        counts["confined_to_endpoint_faces_if_restored"] += bool(incident) and not remote
        counts["magnetically_silent_with_static_residual_if_restored"] += not incident and harmonic > 0
        rows.append({"edge": [a, b], "rank": rank, "archived_left_outward_thirds": outward,
                     "initial_relative_coulomb_energy": str(coulomb),
                     "radiative_energy_if_restored": str(energy),
                     "stationary_harmonic_energy_if_restored": str(harmonic), **series})
    return {"archive_release": "20261203-electric-seams-v1", "census": census,
            "camera": {"center": chart["center"], "radius": chart["radius"], "enrolled_seams": len(edges),
                       "components": components, "active_faces": len(faces),
                       "receiver_last_tick": FIELD_TICKS, "magnetic_bin_e": str(MAGNETIC_BIN),
                       "harmonic_dimension": len(edges) - divergence.rows - len(faces),
                       "counts": dict(counts), "contacts": rows}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    readings = report()
    if args.verify:
        require(matches(HERE / "contact-survey.json", readings), "Different contact or field survey")
        print("Verified five signed contact censuses and every camera face's magnetic visibility.")
    else:
        print(json.dumps(readings, indent=2))
