"""Run a newly booked continuation on the verified v2 Level 202 primary cut.

python3 level202_continuation.py BUFFERED_REPLAY --output DIRECTORY

Only a single vacancy receives a launch grant. A sharp material read, the last
shared receipt, local enrollment and finite per-home visit memory admit the next
exchange. A fresh matched cohort may interrupt the exchange after the first
receipt. This apparatus is a changed scope of service relative to v2.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter, deque
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from level202_primary import HASHES

sys.path.insert(0, str(Path(__file__).resolve().parents[5]))
from model.experiments.joined_seam.replay import charged_write, VACANT, DOUBLE


def require(value, reason):
    if not value:
        raise ValueError(reason)


def graph_ball(graph, source, radius=None, targets=()):
    distances = {source: 0}
    waiting = set(targets) - {source}
    frontier = deque([source])
    while frontier:
        i = frontier.popleft()
        if radius is not None and distances[i] >= radius:
            continue
        for peer in graph[i]:
            j = int(peer)
            if j != 0xffffffff and j not in distances:
                distances[j] = distances[i] + 1
                frontier.append(j)
                waiting.discard(j)
        if targets and not waiting:
            break
    require(not waiting, "Selected receiver outside retained geometry")
    return distances


def calibrated_detectors():
    # Sharp collar comparison followed by unwrite. A fresh known double gives
    # a strict absolute-contrast click exactly on a vacancy. The five single
    # columns all give the same answer, so a private Choi reference is allowed.
    signed = {}
    double_click = {}
    for i in range(7):
        written = charged_write(i, DOUBLE)
        double_click[i] = sum(abs(a)**2 for (_, d, _, _), a in written.items() if abs(d) == 2)
        require(double_click[i] == int(i == VACANT), "Known-double vacancy witness")
    for i in range(1, 6):
        for pair, expected in (((VACANT, i), -1), ((i, VACANT), 1)):
            written = charged_write(*pair)
            signed[pair] = {d for _, d, _, _ in written}
            require(signed[pair] == {expected}, "Sharp signed-collar outcome")
    return {"vacant_vs_known_double_click": 1, "five_held_single_columns_click": [0]*5,
            "double_vs_known_double_click": 0, "moving_vacancy_signed_contrast_before_after": [-1, 1]}


def eligible_adjacency(nodes, rows, graph, reverse):
    # Radius defines a declared apparatus boundary, enrolled from both ends.
    adjacency = {}
    for i in nodes:
        if rows[i, 1] != 0 and rows[i, 2] != 1:
            continue
        edges = []
        for slot, peer in enumerate(graph[i]):
            j = int(peer)
            if j not in nodes or rows[i, 4+slot] >> 4 != 0:
                continue
            back = int(reverse[i, slot])
            require(back < 3 and int(graph[j, back]) == i and int(reverse[j, back]) == slot,
                    "Reciprocal adjacency")
            require(rows[j, 4+back] >> 4 == 0 and int(rows[i, 7]) & (1 << slot)
                    and int(rows[j, 7]) & (1 << back), "Joint v2 quiet/enrollment receipt")
            if rows[j, 2] == 1 or rows[j, 1] == 0:
                edges.append((slot, j, back))
        adjacency[i] = edges
    return adjacency


def source_sizes(adjacency, rows):
    component, sizes = {}, []
    for i in adjacency:
        if rows[i, 2] != 1 or i in component:
            continue
        k = len(sizes)
        component[i] = k
        pending = [i]
        count = 0
        while pending:
            a = pending.pop()
            count += 1
            for _, b, _ in adjacency[a]:
                if rows[b, 2] == 1 and b not in component:
                    component[b] = k
                    pending.append(b)
        sizes.append(count)
    return {i: sum(sizes[k] for k in {component[b] for _, b, _ in neighbours if b in component})
            for i, neighbours in adjacency.items() if rows[i, 1] == 0}


def coupled_walk(root, adjacency, rows, graph, invert_after_first=False, capture_domain=None):
    # The stack realizes the distributed entry-seam records. Fresh slots are
    # tried in their native local order. Returns use only that home's entry slot.
    stock, stamp = {}, {}
    path, entered = [root], {root: None}
    history = []
    identities = lambda i: stock.get(i, i)
    stop = "tour closed at source"
    max_stack = 0
    capture = None
    while path:
        i = path[-1]
        if rows[identities(i), 1] != 0:
            stop = "held launch permission, current home read occupied"
            break
        choices = [(s, j, b) for s, j, b in adjacency[i] if j not in entered and rows[j, 2] == 1]
        if capture_domain is not None:
            for s, jvec in enumerate(graph[i]):
                j = int(jvec)
                if j in capture_domain and rows[j, 1] == 2 and rows[i, 4+s] >> 4 == 0:
                    require(rows[identities(j), 1] == 2, "Capture stock already changed")
                    capture = (i, s, j, int(stamp.get(i, 0)), len(history)+1)
                    stop = "strict double-vacancy capture"
                    break
            if capture is not None:
                break
        if choices:
            s, j, b = choices[0]
            mode = "out"
            entered[j] = (b, i, s)
            path.append(j)
            max_stack = max(max_stack, len(path)-1)
        elif len(path) > 1:
            mode = "return"
            s, j, b = entered[i]
            path.pop()
        else:
            break
        source_stock, receiver_stock = identities(i), identities(j)
        emit = len(history)+1
        prior_i, prior_j = stamp.get(i, 0), stamp.get(j, 0)
        require(prior_i == emit-1 and rows[source_stock, 1] == 0 and rows[receiver_stock, 1] == 1,
                "A handoff failed its preceding receipt or actual sharp load guard")
        # Receiver receipt at emit records (self,peer)=(0,1). Sender records
        # (1,0). The material stock identities are a bookkeeping audit only.
        stock[i], stock[j] = receiver_stock, source_stock
        stamp[i] = stamp[j] = emit
        history.append([emit, i, s, j, b, mode, prior_i, prior_j, source_stock, receiver_stock])
        if invert_after_first and emit == 1:
            # Matched source intervention *after* the common first receipt:
            # perform one extra native SWAP at this same booked exchange before
            # releasing the pending continuation. Leave its permission intact.
            stock[i], stock[j] = stock[j], stock[i]
    return history, stock, max_stack, stop, capture


def sample(root, extent, adjacency, rows, graph, reverse, base, keys, ball):
    history, final, depth, stop, _ = coupled_walk(root, adjacency, rows, graph)
    require(len(history) == 2*extent and all(i == v for i, v in final.items()), "Tour failed restoration")
    first = {e[3]: e[0] for e in history if e[5] == "out"}
    distances = graph_ball(graph, root, targets=list(first))
    receiver = max(first, key=lambda i: (distances[i], -first[i]))
    arrival = first[receiver]
    intervened, changed, _, reason, _ = coupled_walk(root, adjacency, rows, graph, invert_after_first=True)
    require(len(intervened) == 1 and intervened[0] == history[0] and all(i == v for i, v in changed.items())
            and receiver != root and arrival > 1 and rows[receiver, 2] == 1, "Matched intervention check")
    visits = Counter(i for e in history for i in (e[1], e[3]))
    prefix, _, _, capture_stop, cap = coupled_walk(root, adjacency, rows, graph, capture_domain=ball)
    require(prefix == history[:len(prefix)], "Capture preparation diverged before its first enabled call")
    capture = None
    if cap is not None:
        i, s, j, writer, event = cap
        back = int(reverse[i, s])
        require(int(graph[j, back]) == i and rows[j, 4+back] >> 4 == 0
                and rows[i, 7] & (1 << s) and rows[j, 7] & (1 << back) and writer == len(prefix),
                "Strict capture failed its joint input or preceding material supplier")
        formation = charged_write(VACANT, DOUBLE)
        require({(d,x,y) for _,d,x,y in formation} == {(-2,4,5),(-2,5,4)}, "Strict output support")
        require(all(formation[c,-2,4,5] == -formation[c,-2,5,4] for c in (0,1)), "Antisymmetric output")
        capture = {"exchange_prefix": len(prefix), "strict_event": event, "vacancy_owner": i,
                   "slot": s, "double_owner": j, "reciprocal_slot": back, "loads_after": [1,1],
                   "signed_collar_as_seen_from_vacancy": -2, "formed_weak_pair": "antisymmetric"}
    return {
        "source_index": root, "source_native_address": str(base+int(keys[root])),
        "distinct_owners": extent+1, "outbound_transfers": extent, "return_transfers": extent,
        "successive_material_transfers": len(history), "prior_transfer_consumption_links": len(history)-1,
        "largest_outbound_tree_depth": depth, "maximum_local_transfer_receipts": max(visits.values()),
        "local_transfer_receipt_histogram": dict(sorted(Counter(visits.values()).items())),
        "original_home_stock_identities_and_loads_restored": True, "closure": stop,
        "farthest_receiver_by_shortest_native_gateway_distance": distances[receiver],
        "farthest_receiver_index": receiver, "farthest_receiver_native_address": str(base+int(keys[receiver])),
        "farthest_receiver_first_live_transfer": arrival, "farthest_receiver_live_load_before_after": [1,0],
        "intervention": {"common_prefix_transfers": 1, "added_operation": "One full stock swap back at the first seam before honoring the identical pending continuation",
                         "following_admissions": len(intervened)-1, "observed_guard": reason,
                         "distant_receiver_load_after_settlement": int(rows[changed.get(receiver,receiver),1]),
                         "distant_known_double_vacancy_click_live_at_receipt": 1,
                         "distant_known_double_vacancy_click_intervened": 0},
        "strict_capture_enabled_at_first_eligible_gate": {"outcome": capture_stop, "capture": capture},
    }, history


def verify_history(history, root, rows, graph, reverse):
    """Decode the saved deliveries independently of the routing implementation."""
    homes, writers, parents = {}, {}, {root: None}
    active = root
    for number, e in enumerate(history, start=1):
        event, i, slot, j, back, direction, prev_i, prev_j, vacant, single = e
        require(event == number and active == i and prev_i == number-1, "Broken authority sequence")
        require(graph[i,slot] == j and graph[j,back] == i and reverse[i,slot] == back,
                "Saved observer endpoints do not share a gateway")
        require(rows[i,4+slot] >> 4 == rows[j,4+back] >> 4 == 0 and
                rows[i,7] & (1 << slot) and rows[j,7] & (1 << back), "Missing quiet enrollment")
        require(writers.get(i,0) == prev_i and writers.get(j,0) == prev_j, "Writer mismatch")
        require((homes.get(i,i), homes.get(j,j)) == (vacant,single) and vacant == root and
                rows[vacant,1] == 0 and rows[single,1] == 1 and rows[single,2] == 1,
                "Saved handoff is not a material change of the admitted stocks")
        if direction == "out":
            require(j not in parents, "Visited home submitted as a first arrival")
            parents[j] = i
        else:
            require(direction == "return" and parents[i] == j, "Wrong return seam")
        homes[i], homes[j] = single, vacant
        writers[i] = writers[j] = event
        active = j
    require(active == root and all(k == v for k,v in homes.items()), "Failed material closure")


def main(folder, output, radius):
    for name, expected in HASHES.items():
        with (folder/name).open("rb") as f:
            require(hashlib.file_digest(f,"sha256").hexdigest() == expected, f"Wrong source {name}")
    geo = json.loads((folder/"geometry.json").read_text())
    n, center = geo["owners"], geo["center_index"]
    rows = np.memmap(folder/"rows.u8", mode="r", dtype="u1", shape=(n,48))
    graph = np.memmap(folder/"neighbors.u32", mode="r", dtype="<u4", shape=(n,3))
    reverse = np.memmap(folder/"reverse.u8", mode="r", dtype="u1", shape=(n,3))
    core = np.memmap(folder/"core-mask.u8", mode="r", dtype="u1")
    keys = np.memmap(folder/"keys.u64", mode="r", dtype="<u8")
    base = int(geo["address_base"])
    require(base+int(keys[center]) == int(geo["center"]), "Wrong center native address")
    with (folder/"keys.u64").open("rb") as f:
        key_digest = hashlib.file_digest(f,"sha256").hexdigest()
    ball = graph_ball(graph, center, radius)
    require(all(core[i] and rows[i,47] for i in ball), "Outside certified reporting core")
    adjacency = eligible_adjacency(ball, rows, graph, reverse)
    sizes = source_sizes(adjacency, rows)
    nearest = min(sizes, key=lambda i: (ball[i], i))
    largest = max(sizes, key=lambda i: (sizes[i], -ball[i], -i))
    result = {"source_release": "20261201-coupled-v2, independent primary-cut replay",
              "booked_extension": "One vacancy grant. Continue on the receiving home's actual vacancy and shared prior receipt. Exchange with the first unvisited held single on a mutually enrolled quiet native seam, in local slot order. Record entry slot. When exhausted, return via entry seam. Stop at exhausted source. Restage blank exchange contacts, retain signed sharp pre/post receipts and private stock references. No per-hop external requests.",
              "domain": "This serial continuation and its finite per-home visit/entry memory are additional services. Edges leaving the named ball are declined. Strict capture is a separate matched variant on the same primary cut. No terminal cohort of the archived run has been spliced into either treatment.",
              "level": geo["level"], "center_index": center, "radius": radius, "patch_owners": len(ball),
              "all_vacancy_sources": len(sizes), "input_sha256": {**HASHES,"keys.u64":key_digest},
              "calibration": calibrated_detectors(), "quantiles_definition": "nearest empirical ranks, all patch vacancies, including isolated sources, of distinct held singles reachable before return",
              "reachable_single_quantiles": {str(q):int(np.quantile(list(sizes.values()),q,method="nearest")) for q in (0,.25,.5,.75,.9,.99,1)},
              "isolated_vacancies": sum(v == 0 for v in sizes.values()), "source_selection": "Nearest vacancy by radius then owner index; separately maximum reachable distinct held singles among all patch vacancies, ties by radius then owner index.",
              "history_columns": ["event","sender","slot","receiver","back_slot","direction","sender_prior_writer_0_means_cut_input","receiver_prior_writer_0_means_cut_input","moved_vacant_stock_origin","moved_single_stock_origin"],
              "record_decode": "Each emitted row has jointly verified source/peer loads (0,1) before SWAP and (1,0) after, with the endpoints reading opposite ordered coordinate conventions. Event index describes the ancestry of this one serialized vacancy. Stock identity tags verify the exact permutation separately from the sharp material detector."}
    cohorts = {}
    for name, root in (("center_nearest",nearest), ("maximum_reach",largest)):
        result[name], cohorts[name] = sample(root,sizes[root],adjacency,rows,graph,reverse,base,keys,ball)
    data = gzip.compress((json.dumps(cohorts,separators=(",",":"))+"\n").encode(),mtime=0)
    output.mkdir(parents=True,exist_ok=True)
    path = output/"level202_continuation_histories.json.gz"
    path.write_bytes(data)
    with gzip.open(path,"rt") as stream:
        saved = json.load(stream)
    for name, records in saved.items():
        verify_history(records, result[name]["source_index"], rows, graph, reverse)
    result["export_verification"] = "Full reread of both saved event streams. Endpoints, enrollment, primary quiet status, prior writer stamps, pre/post sharp loads, incoming stock identity, DFS returns and permutation closure verified independently."
    result["finite_bound"] = "For this one-grant instrument, n newly visited occupied homes give exactly n first visits and n parent returns. Height in transfer events is 2n and each observer signs at most twice its native degree. The closed radius-384 experiment does not determine the component size or temporal depth under any other booking or scale."
    result["detector_reporting"] = "Pre/post sharp signed contrast is the measured event readout evaluated on the transferred archived material sectors. Known-double click probabilities are exact calibrated consequences on matched cohorts. No destructive double capture is inserted into the uninterrupted tours."
    result["history_file"] = path.name
    result["history_sha256"] = hashlib.sha256(data).hexdigest()
    (output/"level202_continuation_results.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("buffered_replay",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--radius",type=int,default=384)
    args = parser.parse_args()
    main(args.buffered_replay,args.output,args.radius)
