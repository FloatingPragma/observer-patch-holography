"""Can a closed array of v3 material readers determine an enclosed source contrast?

Use the deposited opposite source switches on the complete level-one sphere.
Compare every nontrivial enrolled ball whose boundary contains neither switch.
The rule for the patches, readers, controls and probabilities is fixed for all
centres. This is a retrospective analysis of the deposited interventions.
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from .. import receipts
from model.candidate_laws.reciprocal_seam_history.source import verified_blob

from .exterior_source_probe import OBSERVATIONS, transfers


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "closed-surfaces.json"
ARCHIVE_HASH = "a90b0a6d997a1832957be84ca96afca0f6112cc333c2f3d41205a05874a9987d"
# Inputs to native terminal probabilities and deliveries. Columns 31--33 and
# 35--39 are draws or their copies, 44--46 are the collar and partner readouts.
DESIGN = [*range(31), 34, *range(40, 44), 45, 47]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def copy_writers(graph, reverse, rows):
    """Identify the joint draws behind all incoming and held-partner bits."""
    writers = [dict() for _ in rows]
    reconstructed = np.full((len(rows), 4), 255, dtype=np.uint8)
    for source in np.flatnonzero(rows[:, 22] == 1):
        r = rows[source]
        kind, slot, chart, trial, blade, axes = map(int, r[[2, 23, 24, 29, 30, 34]])
        require(kind in (1, 2) and slot < 3, "Invalid booked stock or destination")
        # A given producer may write both a receiver and its actual partner.
        # Retaining its identity preserves correlations between those copies.
        dependence = (int(source), kind, chart, trial, blade if kind == 1 else axes)
        dest, rev = int(graph[source, slot]), int(reverse[source, slot])
        require(rev not in writers[dest], "Two writers occupy one incoming slot")
        writers[dest][rev] = dependence
        raw, corrected = r[31:33] if kind == 1 else (r[35] & 1, r[36] & 1)
        reconstructed[dest, rev] = 8 * kind + 2 * raw + corrected
        if kind == 2:
            require(int(r[3]) < 3, "Missing formed partner")
            partner = int(graph[source, int(r[3])])
            require(3 not in writers[partner] and rows[partner, 45] == axes // 4,
                    "Uncorroborated held-partner axis")
            writers[partner][3] = dependence
            reconstructed[partner, 3] = (r[35] >> 1) | ((r[36] >> 1) << 1)
    require(np.array_equal(rows[:, [37, 38, 39, 46]], reconstructed),
            "Source and recipient copies disagree")
    return writers


def compare_cut(rows, shell, boundary, flows, route, same_writers):
    """Records at both ends of all crossing enrolled links, in native port order."""
    low, high = rows
    equal_design = (np.array_equal(low[boundary][:, DESIGN], high[boundary][:, DESIGN])
                    and np.all(same_writers[boundary]))
    equal_reads = np.array_equal(low[boundary], high[boundary])
    require(not equal_design or equal_reads, "Identical terminal inputs gave different panel records")
    sharp_flux = [sum(int(shell[a]) - int(shell[b]) for a, b in flow) for flow in flows]
    contrast = sharp_flux[1] - sharp_flux[0]
    stock = rows[:, shell, 1].astype(int).sum(axis=1)
    require(int(stock[1] - stock[0]) + contrast == 2, "Inventory continuity fails on this cut")
    require(not equal_reads or contrast == 0, "A changed crossing evaded its readers")
    # Positive Gauss control: two units along a certified chain, with a sink
    # at the counter-source. Intermediate incidences cancel for any cut.
    control = sum(2 * (int(shell[a]) - int(shell[b])) for a, b in zip(route, route[1:]))
    require(control == 2, "Control source or sink missing from the cut")
    return equal_design, equal_reads, contrast, int(stock[1] - stock[0])


def run():
    require(sha256(OBSERVATIONS.read_bytes()).hexdigest() == ARCHIVE_HASH, "Observation archive differs")
    with np.load(OBSERVATIONS, allow_pickle=False) as data:
        graph, reverse, reference = (data[key] for key in ("neighbors", "reverse", "first_receipts"))
        rows, histories = data["rows"][1], data["histories"][1]
        native = verified_blob("coupled_run.cpp")
        require(sha256(native).hexdigest()
                == str(data["native_kernel_sha256"]), "Terminal kernel differs from the archived run")
    n = len(graph)
    require(rows.shape == (80, 2, 80, 48) and histories.shape == (n, 2, n, n)
            and np.all(reference != 65535), "Expected both complete fixed-total arms at every source")
    # A geometric adjacency without mutual enrollment does not define a
    # crossing in this survey. Incoming terminal copies retain their producer.
    owners, slots = np.indices(graph.shape)
    enrolled = (rows[0, 0, :, 7, None] >> slots) & 1
    shared = (enrolled & enrolled[graph, reverse]).astype(bool)
    endpoints, seam_slots = np.where(shared & (owners < graph))
    peers = graph[endpoints, seam_slots]
    totals = dict(cuts=0, identical_material_panels=0, identical_terminal_laws_certified=0,
                  different_material_panels=0, changed_sharp_flux=0, routed_control_flux_two=0)
    sources = []
    witness = None
    for source in range(n):
        radius = (reference[:, source] >> 4).astype(int)
        counter = int(np.argmax(radius))
        arm, journal = rows[source], histories[source]
        require(np.all(arm[:, :, 7] == rows[0, 0, :, 7]), "Enrollment changed between comparisons")
        require(np.array_equal(arm[:, [source, counter], 0], [[0, 2], [2, 0]])
                and np.array_equal(np.flatnonzero(arm[0, :, 0] != arm[1, :, 0]), sorted((source, counter))),
                "Preparation is not the fixed-total source relocation")
        # Removing only the two announced values leaves every independent
        # first-arrival time, supplier and payload; this determines the seals.
        require(np.array_equal(journal & 0xfff3, np.broadcast_to(reference & 0xfff3, journal.shape)),
                "Time or ingress changed in the two complete histories")
        require(np.all(((journal >> 2) & 3) == arm[:, None, :, 0]), "Received a false source fact")
        route = [counter]
        while route[-1] != source:
            i = route[-1]
            slot = int(reference[i, source] & 3)
            require(slot < 3 and shared[i, slot], "Unenrolled control path")
            peer = int(graph[i, slot])
            require(radius[peer] + 1 == radius[i], "Invalid control path receipt")
            route.append(peer)
        route.reverse()
        flows = [transfers(graph, reverse, r) for r in arm]
        left, right = (copy_writers(graph, reverse, r) for r in arm)
        same_writers = np.array([u == v for u, v in zip(left, right, strict=True)])
        silent_mask = 0
        for k in range(1, radius[counter] - 1):
            shell = radius <= k
            crossed = shell[endpoints] != shell[peers]
            boundary = np.unique(np.concatenate((endpoints[crossed], peers[crossed])))
            require(len(boundary) and source not in boundary and counter not in boundary,
                    "Boundary touches a switched home")
            certified, same, flux, inside = compare_cut(arm, shell, boundary, flows, route, same_writers)
            totals["cuts"] += 1
            totals["identical_material_panels"] += int(same)
            totals["different_material_panels"] += int(not same)
            totals["identical_terminal_laws_certified"] += int(certified)
            totals["changed_sharp_flux"] += int(flux != 0)
            totals["routed_control_flux_two"] += 1
            if certified:
                silent_mask |= 1 << k
                if witness is None:
                    witness = dict(source=source, counter=counter, journal_radius=k, boundary=boundary.tolist(),
                                   crossing_seams=int(crossed.sum()), enclosed_owners=int(shell.sum()),
                                   settled_load_difference=inside, native_flux_difference=flux,
                                   control_route=route)
        # Bit k certifies identical laws at boundary k. Remaining tested cuts
        # are retained, including comparisons where the sufficient check fails.
        sources.append([counter, int(radius[counter]) - 2, silent_mask])
    require(witness is not None and totals["different_material_panels"] > 0
            and totals["changed_sharp_flux"] > 0, "Positive or negative surface comparison was lost")
    return {"archive_sha256": ARCHIVE_HASH, "totals": totals, "first_certified_surface": witness,
            "by_source_counter_max_radius_certified_mask": sources}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(receipts.matches(RECEIPT, result), "Closed-surface receipt differs")
        print("Verified the source relocations, independent surface readouts and Gauss controls.")
    else:
        print(json.dumps(result, indent=2))
