"""Two-stock exchange and a local return survey on a three-cell path into the enclosure."""

import argparse
from hashlib import sha256
import json
from math import ceil, log, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ...receipts import matches
from .source import fixtures, require


HERE = Path(__file__).parent
CUTS = (0, 4, 8, 12, 16, 20, 24)
SHOTS = 2**20
SQRT2 = sqrt(2)
INPUTS = np.array([[1, 0], [0, 1], [1/SQRT2, 1/SQRT2], [1/SQRT2, 1j/SQRT2]])
ARMS = ("first", "orthogonal", "plus", "plus_i", "outside", "parked_inside", "parked_outside")
# Each circuit has seven arms with three exterior number bins and four additional
# independent interior custody bins for each of the four central qubit preparations.
FAMILY = 6 * len(CUTS) * (len(ARMS)*3 + len(INPUTS)*4)
RADIUS = sqrt(log(2*FAMILY/.01)/(2*SHOTS)) + 3e-12


def corridor(fixture):
    """Keep the internal seams of three stations and their two registered contacts."""
    left, right = fixture.cuts[0]
    middle, entry = divmod(left, 12)
    exterior, launch = divmod(right, 12)
    links = [(a, b) if i == 0 else (b, a) for i, a, j, b in fixture.gateways
             if {i, j} == {0, middle}]
    require(len(links) == 1 and fixture.rings[middle] == 1 and fixture.rings[exterior] == 2,
            "The booked boundary cut lacks its unique inward contact")
    inner, peer = links[0]
    edges = [(12*i+a, 12*i+b) for i in range(3) for a, b in fixture.internal]
    edges.extend([(inner, 12+peer), (12+entry, 24+launch)])
    return edges, 24+launch, [fixture.cells[i] for i in (0, middle, exterior)]


def sector(n, edges, q):
    """Apply each swap for every possible spectator, excluding both occupied endpoints."""
    a, b = np.array(edges).T
    if q == 1:
        words = np.arange(n)[:, None]
        source, target = a, b
    else:
        require(q == 2, "The material survey requires one or two weak tags")
        words = np.column_stack(np.triu_indices(n, k=1))
        edge, spectator = np.nonzero((np.arange(n) != a[:, None]) & (np.arange(n) != b[:, None]))
        source = pair_index(n, a[edge], spectator)
        target = pair_index(n, b[edge], spectator)
    size = len(words)
    diagonal = np.bincount(source, minlength=size) + np.bincount(target, minlength=size)
    rows = np.concatenate((source, target, np.arange(size)))
    cols = np.concatenate((target, source, np.arange(size)))
    weights = np.concatenate((-np.ones(2*len(source)), diagonal))/2
    return coo_matrix((weights, (rows, cols)), shape=(size, size)).tocsr(), words


def pair_index(n, a, b):
    """Rank distinct unordered addresses in lexicographic order."""
    i, j = np.minimum(a, b), np.maximum(a, b)
    return i*(2*n-i-1)//2 + j-i-1


def center_basis(fixture):
    first, second = np.asarray(fixture.basis[0], float)
    first = first/np.linalg.norm(first)
    other = second - (first @ second)*first
    return np.column_stack((first, other/np.linalg.norm(other)))


def center_custody(fixture, mouth):
    """A fivefold rotation averaging to zero forbids any word with an empty center."""
    graph = nx.from_edgelist(fixture.internal)
    for mapping in nx.algorithms.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        if mapping[mouth] != mouth:
            continue
        perm = np.array([mapping[i] for i in range(12)])
        powers = [np.arange(12)]
        for _ in range(5):
            powers.append(perm[powers[-1]])
        if np.array_equal(powers[5], powers[0]) and not np.array_equal(powers[1], powers[0]):
            rays = np.array(fixture.basis[0], int).T
            require(not np.any(sum(rays[p] for p in powers[:5])), "Source has a rotation-invariant component")
            return
    raise ValueError("No centered fivefold custody witness")


def evolve(h, launch):
    return expm_multiply(-1j*h, launch, start=CUTS[0], stop=CUTS[-1], num=len(CUTS))


def laws(fixture):
    edges, entry, cells = corridor(fixture)
    center_custody(fixture, edges[-2][0])
    basis = center_basis(fixture)
    one, _ = sector(36, edges, 1)
    h, words = sector(36, edges, 2)
    start = np.zeros((len(words), 2))
    start[pair_index(36, np.arange(12), entry)] = basis
    outer_cell, _ = sector(12, fixture.internal, 1)
    outer_ray = np.asarray(fixture.columns[fixture.outside])
    require(np.max(abs(outer_cell @ outer_ray - 3*outer_ray)) == 0 and one[entry, entry] == 3,
            "The exterior reference differs in launch energy")
    require(np.max(abs(start.T @ (h @ start) - 6*np.eye(2))) < 1e-12,
            "Launch energies differ across the two compact modes")
    wave = evolve(h, start)
    # The outer source sits in a separate active twelve-port cell in both arms.
    # Its eigenphase factors out of every measured exterior occupation.
    reference = evolve(one, np.eye(36)[:, entry])
    parked_edges = edges[:-2] + edges[-1:]
    parked = evolve(sector(36, parked_edges, 1)[0], np.eye(36)[:, entry])
    parked_wave = evolve(sector(36, parked_edges, 2)[0], start[:, 0])
    ext = (words >= 24).sum(axis=1)
    center = (words < 12).sum(axis=1)
    one_center = center == 1
    cuts = []
    for t, psi in enumerate(wave):
        require(np.max(abs(psi.conj().T @ psi - np.eye(2))) < 1e-10,
                "Two-stock pulse lost its normalized preparations")
        effects = [psi[ext == k].conj().T @ psi[ext == k] for k in range(3)]
        exterior = {name: np.array([(v.conj() @ e @ v).real for e in effects])
                    for name, v in zip(ARMS[:4], INPUTS, strict=True)}
        custody = {}
        for name, v in zip(ARMS[:4], INPUTS, strict=True):
            ket = psi @ v
            # Read the original ray on the one-tag subspace of the center cell.
            # Sum over the other port without projecting it on any selected outcome.
            amp = np.zeros((12, 24), dtype=complex)
            a, b = words[one_center].T
            amp[a, b-12] = ket[one_center]
            returned = np.linalg.norm((basis @ v).conj() @ amp)**2
            per_number = np.bincount(center, weights=abs(ket)**2, minlength=3)
            require(per_number[0] < 1e-20, "Center lost both tags despite the rotation witness")
            custody[name] = np.array([per_number[0], returned, per_number[1]-returned, per_number[2]])
        def one_exterior(ket):
            return np.array([np.sum(abs(ket[:24])**2), np.sum(abs(ket[24:])**2), 0.])
        exterior["outside"] = one_exterior(reference[t])
        exterior["parked_inside"] = np.bincount(ext, weights=abs(parked_wave[t])**2, minlength=3)
        exterior["parked_outside"] = one_exterior(parked[t])
        require(np.max(abs(exterior["parked_inside"] - exterior["parked_outside"])) < 1e-11,
                "The disconnected source changed the probe response")
        # Vacuum at the exterior station is a binary event for any source density matrix.
        cuts.append((exterior, custody, np.linalg.eigvalsh(effects[0])))
    return cells, entry % 12, cuts


def survey(law, label):
    require(np.min(law) > -1e-11 and abs(sum(law)-1) < 1e-10, "Incomplete detector law")
    p = np.round(np.clip(law, 0., 1.), 12)
    p /= sum(p)
    seed = int.from_bytes(sha256(label.encode("ascii")).digest()[:16], "big")
    return np.random.Generator(np.random.PCG64(seed)).multinomial(SHOTS, p).tolist()


def measured_effect(vacuum):
    a, b, x, y = vacuum
    mid = (a+b)/2
    cross = complex(x-mid, mid-y)
    return np.array([[a, cross], [cross.conjugate(), b]])


def tomography(counts, eigenvalues, radius, reference):
    """Enclose the response for all source density matrices using the four fixed source settings."""
    vacuum = np.array([counts[name][0] for name in ARMS[:4]])/SHOTS
    measured = np.linalg.eigvalsh(measured_effect(vacuum))
    effect_radius = (1+2*SQRT2)*radius
    require(np.max(abs(measured-eigenvalues)) <= effect_radius,
            "Detector tomography rejects the compact-space effect")
    blank = counts[reference][0]/SHOTS
    lo = measured[0]-effect_radius-blank-radius
    hi = measured[1]+effect_radius-blank+radius
    spread = max(0., np.ptp(measured)-2*effect_radius, np.ptp(vacuum)-2*radius)
    return {"all_central_sources_minus_"+reference+"_interval":
            [int(np.floor(lo*1e7))/1e7, ceil(hi*1e7)/1e7],
            "source_spread_lower": int(np.floor(spread*1e7))/1e7}


def panel(fixture):
    cells, launch_port, readings = laws(fixture)
    service = []
    for cell, neighbor in zip(cells[:-1], cells[1:], strict=True):
        i, j = fixture.cells.index(cell), fixture.cells.index(neighbor)
        matches_link = [s for g, s in zip(fixture.gateways, fixture.service, strict=True)
                        if {i, j} == {g[0], g[2]}]
        require(len(matches_link) == 1, "The selected path lacks its registered appointment")
        service.append(matches_link[0][3] >> 4)
    records = []
    for exposure, (ext, custody, eigenvalues) in zip(CUTS, readings, strict=True):
        base = f"oph/compact-scatter/1/{fixture.board}/{fixture.footprint}/{exposure}"
        exterior = {name: survey(law, f"{base}/exterior/{name}") for name, law in ext.items()}
        center = {name: survey(law, f"{base}/center/{name}") for name, law in custody.items()}
        for counts, predictions in ((exterior, ext), (center, custody)):
            for name in counts:
                require(sum(counts[name]) == SHOTS and
                        np.max(abs(np.array(counts[name])/SHOTS - predictions[name])) <= RADIUS,
                        "A counted meter rejects the registered exchange")
        records.append({"exposure": exposure, "exterior_counts": exterior, "center_counts": center,
                        "vacuum_eigenvalues": (eigenvalues.round(8)+0.).tolist(),
                        "outside_vacuum": round(float(ext["outside"][0]), 8),
                        **tomography(exterior, eigenvalues, RADIUS, "outside")})
    return {"board": fixture.board, "footprint": fixture.footprint, "active_path": cells,
            "launch_port": launch_port, "parked_source_cell": fixture.cells[fixture.outside],
            "archived_appointment_classes_along_path": service,
            "records": records}


def result():
    return {"shots_per_meter": SHOTS, "simultaneous_99_percent_bins": FAMILY,
            "exterior_outcomes": ["zero", "one", "two"],
            "center_outcomes": ["zero", "one_in_prepared_mode", "one_orthogonal", "two"],
            "fixtures": [panel(f) for f in fixtures()]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    measured = result()
    if args.verify:
        require(matches(HERE/"scattering.json", measured), "Different compact-source scattering receipt")
        print("Verified exterior response and interior custody on six registered paths")
    else:
        print(json.dumps(measured, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
