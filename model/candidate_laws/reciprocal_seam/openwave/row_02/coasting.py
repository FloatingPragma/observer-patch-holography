"""Park a tagged full-stock transfer and read its freely serviced neighbours."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT
from ..row_04.free_meter import SIZE
from ...v3.thermal_probes.work.work_probe import before, instrument, observed, step
from .core_bookings import HERE, INPUT, INPUT_SHA256, level202_rows, require
from .herald import quiet_return, single_pair_laws


SHOTS = 256
SEED = 2026120227


def swap_test():
    # Pull every single-stock matrix unit through a full two-stock SWAP.
    # Equality of these operators also holds tensored with any spectator identity.
    order = np.arange(SIZE**2).reshape(SIZE, SIZE).T.ravel()
    identity = np.eye(SIZE, dtype=int)
    for a, b in product(range(SIZE), repeat=2):
        matrix = np.outer(identity[a], identity[b])
        left = np.kron(matrix, identity)
        require(np.array_equal(left[np.ix_(order, order)], np.kron(identity, matrix)),
                "Swap failed to carry the full code")
    return SIZE**2


def later(history, owner, cut):
    return [event for event in history(owner)[2] if event[0] > cut]


def select_path(history, root, herald, cut):
    # The added launch gates can use any enrolled neighbour that holds a single
    # at this cut. They do not consume or reorder an archived primary service.
    def singles(owner):
        return sorted(peer for _, peer, *_ in history(owner)[2]
                      if before(history, peer, cut + 1) == 1)

    routes = []
    for middle in singles(root):
        if middle == herald:
            continue
        for end in singles(middle):
            path = [root, middle, end]
            if len({herald, *path}) != 4:
                continue
            if all(any(e[1] not in {herald, *path} for e in later(history, s, cut)) for s in path):
                routes.append(path)
    require(routes, "No enrolled two-step path with fresh outward contacts at every stop")
    return min(routes), len(routes)


def check_weights(history, path, cut):
    singles = [i for i, load in enumerate(LOADS) if load == 1]
    for left, right in zip(path, path[1:]):
        measure = instrument(history, (left, right), rank=cut + 1)

        def energy(codes, model):
            return measure(tuple(LOADS[i] for i in codes), model)

        for i, j, weight, model in product(singles, singles, range(9), ("site", "bond")):
            stocks, new_weight = step((i, j), weight, "swap", energy, model)
            require(stocks == (j, i) and new_weight == weight, "Equal-load transfer changes weight")


def unconditioned_population(history, owner):
    # The Z aperture reports lower, outside, upper. Initially held singles have
    # a maximally mixed five-code marginal; other formed singlets have I/2.
    initial, _, contacts = history(owner)
    if any(e[4] == 1 for e in contacts):
        return np.array([0.5, 0., 0.5])
    if initial == 1:
        return np.array([0.2, 0.6, 0.2])
    return np.array([0., 1., 0.])


def run_source(history, birth):
    root, herald = birth["endpoints"]
    cut = birth["formation_rank"]
    launch = next(e for e in history(root)[2] if e[4] == 1)
    require(launch[:4] == (cut, herald, *birth["formation_loads"]), "Wrong native birth")
    order = [DOUBLE if load == 2 else VACANT for load in birth["formation_loads"]]
    law = single_pair_laws(order)["formed"]
    path, eligible = select_path(history, root, herald, cut)
    check_weights(history, path, cut)
    witnesses = {}
    recorder_sites = {herald, *path}
    for owner in path:
        records = []
        for rank, peer, q, p, decision in later(history, owner, cut):
            require(q == 1 and decision == 0, "Unexpected native service on a launch site")
            records.append({"peer": peer, "rank": rank, "own_load": q, "peer_load": p})
            recorder_sites.add(peer)
        witnesses[str(owner)] = records
    # All reporters use one local Z aperture at primary closure, before any
    # terminal reservation. Separate conditional copies per site avoid treating
    # the other stations' readings as statistically independent on one sphere.
    panels = []
    for gates, stop in enumerate(path):
        origin = {site: site for site in recorder_sites}
        for left, right in zip(path[:gates], path[1:gates+1]):
            origin[left], origin[right] = origin[right], origin[left]
        require(origin[stop] == root and origin[herald] == herald, "Broken transfer itinerary")
        release = []
        delta = {}
        for site in sorted(recorder_sites):
            probs, counts = [], []
            for h in (0, 1):  # lower, upper on the birth partner
                stock = origin[site]
                if stock == root:
                    p = [float(x / sum(law.row(h))) for x in law.row(h)]
                    population = np.array([p[0], p[2], p[1]])
                elif stock == herald:
                    population = np.array([1-h, 0, h], dtype=float)
                else:
                    population = unconditioned_population(history, stock)
                rng = np.random.default_rng(np.random.SeedSequence([SEED, root, gates, site, h]))
                counts.append(rng.multinomial(SHOTS, population).tolist())
                probs.append(population.tolist())
            contrast = probs[1][0] - probs[0][0]
            if contrast:
                delta[str(site)] = contrast
            release.append({"site": site, "probabilities": probs, "sample_counts": counts})
        require(delta == {str(stop): 1., str(herald): -1.}, "Release contrast differs")
        fresh = [e["peer"] for e in witnesses[str(stop)] if e["peer"] not in {herald, *path}]
        panels.append({"commanded_swaps": gates, "destination": stop,
                       "later_quiet_contacts_to_fresh_peers": fresh,
                       "site_weight_gain_half_units": 0, "bond_weight_gain_half_units": 0,
                       "nonzero_lower_probability_changes": delta, "release_measurements": release})
    return {"candidate": root, "herald": herald, "cut_after_dependency_rank": cut,
            "route": path, "eligible_two_step_routes": eligible,
            "matched_native_later_contacts": witnesses, "trials": panels}


def run(material):
    core_path = HERE / "core-bookings.json"
    core = json.loads(core_path.read_text())
    require(sha256(INPUT.read_bytes()).hexdigest() == core["run_receipt_sha256"] == INPUT_SHA256,
            "Wrong run receipt")
    read = level202_rows(material, json.loads(INPUT.read_text()))
    history = observed(lambda owner: read(np.uint64(owner)))
    sources = [run_source(history, birth) for birth in core["selected_pairs"]]
    return {"release": core["release"], "seed": core["seed"],
            "input_sha256": core["input_sha256"],
            "selected_sources_receipt_sha256": sha256(core_path.read_bytes()).hexdigest(),
            "native_address_offset_base": core["native_address_offset_base"],
            "protocol": "After the named rank, herald on the original higher endpoint. Insert zero, one or two full local stock SWAPs on enrolled singles before the next original primary rank. Park the mover and complete the remaining original services. Read the local weak Z aperture on validation copies at primary release.",
            "path_selection": "Lexicographically first two-step route that avoids the herald, has distinct single-load sites at the cut and gives each possible stop a later native contact outside the entire path and herald.",
            "quiet_identity_basis_columns": quiet_return(), "swap_matrix_units_verified": swap_test(),
            "weight_check": "Both site and enrolled-bond weights were propagated on every single-code basis input and every one of the nine weight rungs at each commanded edge. A SWAP exchanges equal sharp loads.",
            "detector_order": "Each site's rows condition on lower then upper birth-partner Z. Their columns count lower, outside, upper release readings. The signed contrast is P(lower | upper herald) minus P(lower | lower herald).",
            "sampling": {"shots_per_station_and_herald": SHOTS, "seed": SEED, "generator": "PCG64"},
            "sources": sources,
            "scope": "Native primary contact receipts certify the sharp history. The mover and weak meters are additions on simulated replicas. Gate count and dependency rank do not calibrate distance, time, work of the controller or impulse."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.material)
    if args.verify:
        require(result == json.loads((HERE / "coasting.json").read_text()), "Coasting receipt differs")
        print("Verified parked, one-swap and two-swap Level 202 release panels")
    else:
        print(json.dumps(result, indent=2))
