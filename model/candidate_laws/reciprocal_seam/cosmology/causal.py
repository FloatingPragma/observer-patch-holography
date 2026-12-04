"""Construct finite Level 202 causal orders from the released comparison records."""

import argparse
from collections import defaultdict, deque
from functools import cache
import gzip
from hashlib import file_digest, sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from .. import RELEASE
from ..runs.read_selected import packed_blocks
from .defects import NativeChart

HERE = Path(__file__).resolve().parent
SPANS = (4, 8, 16, 24, 32, 48)
PINNED_READINESS_SPANS = (16, 32, 48, 64, 96, 128)
SOURCE_DIGESTS = (
    "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1",
    "de9c49ec42ac42407e5ae7b99769b1100e94c415451c8d6a29e5190f2e3c27e5",
)
MATERIAL = {
    "keys.u64": ("<u8", ()), "neighbors.u32": ("<u4", (3,)),
    "core-mask.u8": ("u1", ()), "rows.u8": ("u1", (48,)), "reverse.u8": ("u1", (3,)),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as file:
        return file_digest(file, "sha256").hexdigest()


class RecordReader:
    def __init__(self, archive, radius):
        self.archive = archive
        self.name = f"level202-r{radius}"
        registry = "supplementary.json" if radius == 7904 else "catalogue.json"
        registered = json.loads((archive / registry).read_text())
        entry = registered["runs"][self.name]
        manifest = archive / entry["manifest"]
        self.manifest_digest = digest(manifest)
        require(registered["release"] == RELEASE and self.manifest_digest == entry["manifest_sha256"],
                "Run manifest differs from the registered electric archive")
        self.manifest = json.loads(manifest.read_text())
        run = self.manifest
        require((run["release"], run["native_kernel_sha256"], run["electric_kernel_sha256"]) ==
                (RELEASE, *SOURCE_DIGESTS), "Unexpected measurement source")
        self.receipt_path = self.checked(run["receipt"])
        self.receipt = json.loads(self.receipt_path.read_text())
        self.geometry = json.loads(self.checked(f"{self.name}/material/geometry.json").read_text())
        self.centre = self.geometry["center_index"]
        self.address_base = int(self.geometry["address_base"])
        electric = json.loads(self.checked(f"{self.name}/material/electric-summary.json").read_text())
        require(self.receipt["base_seed"] == electric["seed"] == run["seed"]
                and self.receipt["base_release"] == electric["release"] == run["release"]
                and electric["electric_sha256"] == run["electric_sha256"], "Different electric preparation")
        self.input_names = {}
        self.rows = {}
        for name, (dtype, tail) in MATERIAL.items():
            rel = f"{self.name}/material/{name}"
            self.input_names[name] = run["files"][rel]["sha256"]
            path = archive / rel
            shape = (run["owners"],) + tail
            require(path.stat().st_size == run["files"][rel]["bytes"] == math.prod(shape)*np.dtype(dtype).itemsize,
                    f"Incorrect extent for {name}")
            self.rows[name] = np.memmap(path, dtype=dtype, mode="r", shape=shape)
        require(self.address_base + self.key(self.centre) == int(self.receipt["observer_native_address"]),
                "Different designated receiver")

    def checked(self, relative):
        path = self.archive / relative
        require(digest(path) == self.manifest["files"][relative]["sha256"], f"Digest differs for {relative}")
        return path

    def key(self, index):
        return int(self.rows["keys.u64"][index])

    def index(self, key):
        ids = np.searchsorted(self.rows["keys.u64"], key)
        require(np.all(ids < len(self.rows["keys.u64"])) and
                np.array_equal(self.rows["keys.u64"][ids], key), "Missing native observer address")
        return int(ids) if np.isscalar(ids) else ids

    def home_load(self, owner):
        return int(self.rows["rows.u8"][owner, 0])

    @cache
    def neighbors(self, i):
        rows, graph = self.rows["rows.u8"], self.rows["neighbors.u32"]
        native = rows[i]
        require(self.rows["core-mask.u8"][i] and native[47] == 1, "Order crosses the certified core")
        result, observed = {}, []
        for slot, peer in enumerate(graph[i]):
            if not (int(native[7]) >> slot & 1):
                continue
            j = int(peer)
            back = int(self.rows["reverse.u8"][i, slot])
            require(j < len(graph) and back < 3 and int(graph[j, back]) == i and
                    int(self.rows["reverse.u8"][j, back]) == slot, "Invalid paired address")
            other = rows[j]
            if not (int(other[7]) >> back & 1):
                continue
            require(self.rows["core-mask.u8"][j] and other[47] == 1, "Enrolled peer outside the core")
            left, right = int(native[4 + slot]), int(other[4 + back])
            rank = int.from_bytes(native[8 + 2*slot:10 + 2*slot], "little")
            require(rank > 0 and rank == int.from_bytes(other[8 + 2*back:10 + 2*back], "little")
                    and left >> 4 == right >> 4 and left >> 4 in (0, 1)
                    and left & 3 == (right >> 2) & 3 and (left >> 2) & 3 == right & 3,
                    "Different witnessed seam comparisons")
            result[slot] = j
            observed.append((rank, left & 3))
        require(not observed or min(observed)[1] == self.home_load(i), "First reading mismatches preparation")
        return result

    def ball(self, centre, radius):
        depth = {centre: 0}
        queue = deque([centre])
        while queue:
            owner = queue.popleft()
            if depth[owner] == radius:
                continue
            for peer in self.neighbors(owner).values():
                if peer not in depth:
                    depth[peer] = depth[owner]+1
                    queue.append(peer)
        return depth

    def journal(self, stop, *, witness=None):
        path = self.checked(self.manifest["journal"])
        found = {}
        for keys, versions, kinds in packed_blocks(path, self.receipt["origin_count"]):
            chosen = versions <= stop
            if witness is not None and keys[0] <= witness <= keys[-1]:
                chosen |= keys == witness
            found.update((int(key), (int(version), int(kind)//4, int(kind)%4))
                         for key, version, kind in zip(keys[chosen], versions[chosen], kinds[chosen], strict=True))
        return found


def replay_cone(reader, span):
    """Propagate origin bits and record which preceding snapshots supplied fresh readings."""
    distances = reader.ball(reader.centre, span)
    owners = sorted(distances, key=reader.key)
    owner_bits = {owner: 1 << i for i, owner in enumerate(owners)}
    values = owner_bits.copy()
    events = [(owner, 0) for owner in owners]
    parents = [() for _ in events]
    indexes = {event: i for i, event in enumerate(events)}
    arrivals = {reader.key(reader.centre): (0, 3, reader.home_load(reader.centre))}
    for version in range(1, span+1):
        following = {}
        for owner in owners:
            if distances[owner]+version > span:
                continue
            merged = values[owner]
            supplies = [indexes[owner, version-1]]
            for slot, peer in sorted(reader.neighbors(owner).items()):
                incoming = values[peer] & ~merged
                merged |= incoming
                if not incoming:
                    continue
                supplies.append(indexes[peer, version-1])
                if owner != reader.centre:
                    continue
                while incoming:
                    bit = incoming & -incoming
                    source = owners[bit.bit_length()-1]
                    arrivals[reader.key(source)] = version, slot, reader.home_load(source)
                    incoming ^= bit
            require(merged != values[owner], "Cone includes an unproductive commit or seal")
            following[owner] = merged
            indexes[owner, version] = len(events)
            events.append((owner, version))
            parents.append(tuple(supplies))
        values = following
    return events, parents, indexes, arrivals


def reflexive_ancestry(parents):
    ancestors = []
    for i, sources in enumerate(parents):
        mask = 1 << i
        for source in sources:
            mask |= ancestors[source]
        ancestors.append(mask)
    return ancestors


def summarize(events, ancestors, members):
    mask = sum(1 << i for i in members)
    n = len(members)
    comparable = sum((ancestors[i] & mask).bit_count()-1 for i in members)
    return {"events": n, "stations": len({events[i][0] for i in members}),
            "comparable_pairs": comparable, "ordering_fraction": 2*comparable/(n*(n-1)) if n > 1 else None}


def intervals(reader, spans, events, parents, indexes):
    ancestry = reflexive_ancestry(parents)
    start = indexes[reader.centre, 0]
    receipts = []
    for span in spans:
        tip = indexes[reader.centre, span]
        past = ancestry[tip]
        previous = {i for i in range(tip+1) if past & (1 << i)}
        diamond = {i for i in previous if ancestry[i] & (1 << start)}
        receipts.append({"span_versions": span, "past_including_tip": summarize(events, ancestry, previous),
                         "closed_diamond": summarize(events, ancestry, diamond),
                         "open_diamond": summarize(events, ancestry, diamond - {start, tip})})
    return receipts


def fixed_span_stability(events, ancestors, centre, latest):
    """Compare the same interval span at every available starting version."""
    index = {event: i for i, event in enumerate(events)}
    rows = []
    for span in SPANS[:-1]:
        starts_by_counts = defaultdict(list)
        for start in range(latest-span+1):
            low, high = index[centre, start], index[centre, start+span]
            lower_tip, upper_past = 1 << low, ancestors[high]
            open_diamond = [j for j in range(low+1, high)
                            if ancestors[j] & lower_tip and upper_past & (1 << j)]
            stats = summarize(events, ancestors, open_diamond)
            starts_by_counts[stats["events"], stats["comparable_pairs"]].append(start)
        rows.append({"span_versions": span,
                     "counts_by_start_versions": [{"interior_events": n, "comparable_pairs": r, "start_versions": starts}
                                                  for (n, r), starts in starts_by_counts.items()]})
    return rows


def readiness_diamond(reader, start, end, span):
    """Count the full prior-version consultation order using exact station distances."""
    origin, target = reader.ball(start, span), reader.ball(end, span)
    stations = [o for o, a in origin.items() if a+target.get(o, span+1) <= span]
    index = {owner: i for i, owner in enumerate(stations)}
    lo = np.array([origin[o] for o in stations], dtype=np.int64)
    hi = np.array([span-target[o] for o in stations], dtype=np.int64)
    low_open, high_open = lo.copy(), hi.copy()
    low_open[index[start]] += 1
    high_open[index[end]] -= 1
    edge_start, edge_end = zip(*[(i, index[q]) for o, i in index.items()
                                 for q in reader.neighbors(o).values() if q in index], strict=True)
    graph = csr_matrix((np.ones(len(edge_start)), (edge_start, edge_end)), shape=(len(index), len(index)))
    totals = [0, 0]

    def triangular(values):
        positive = np.maximum(values, 0)
        return positive*(positive+1)//2

    for first in range(0, len(index), 128):
        batch = np.arange(first, min(first+128, len(index)))
        distance = dijkstra(graph, directed=False, unweighted=True, indices=batch, limit=span)
        steps = np.maximum(np.where(np.isfinite(distance), distance, span+1).astype(np.int64), 1)
        for i, (low, high) in enumerate(((lo, hi), (low_open, high_open))):
            # Starting versions t lie between low[x] and high[x]. For each t,
            # count ending versions u in [low[y], high[y]] with u >= t + d.
            high_margin = high[None, :]-steps+1
            low_margin = low[None, :]-steps
            count = triangular(high_margin-low[batch, None]) - triangular(high_margin-high[batch, None]-1)
            count -= triangular(low_margin-low[batch, None]) - triangular(low_margin-high[batch, None]-1)
            totals[i] += int(count.sum())
    n = int((hi-lo+1).sum())

    def stats(events, comparable):
        return {"events": events, "comparable_pairs": comparable,
                "ordering_fraction": 2*comparable/(events*(events-1))}
    return {"span_versions": span, "endpoint_separation_in_enrolled_hops": origin[end],
            "start_offset": reader.key(start), "end_offset": reader.key(end), "stations": len(stations),
            "closed_diamond": stats(n, totals[0]), "open_diamond": stats(n-2, totals[1])}


def independent_readiness(reader, span, census):
    events, _, indexes, _ = replay_cone(reader, span)
    parents = [()] * len(events)
    for i, (owner, time) in enumerate(events):
        if time:
            parents[i] = tuple(indexes[o, time-1] for o in (owner, *reader.neighbors(owner).values()))
    check = intervals(reader, (span,), events, parents, indexes)[0]
    for kind in ("closed_diamond", "open_diamond"):
        require(all(check[kind][k] == v for k, v in census[kind].items()),
                "Distance formula and explicit readiness ancestry differ")


def selected_route(reader):
    receipt = reader.receipt
    relative = reader.name + "/" + receipt["route"]
    with gzip.open(reader.checked(relative), "rt") as source:
        steps = np.array([list(map(int, row.split())) for row in source], dtype=np.int64)
    receivers = reader.index(steps[:, 0])
    suppliers = reader.index(steps[:, 3])
    versions = steps[:, 1]
    require(np.array_equal(versions, np.arange(receipt["last_exact_version"], 0, -1))
            and np.array_equal(suppliers[:-1], receivers[1:])
            and receivers[0] == reader.centre
            and steps[-1, 3] == receipt["deepest_origin_key_offset"]
            and reader.home_load(int(suppliers[-1])) == receipt["deepest_origin_load"],
            "Reported route does not connect the named origin to the centre")
    # Read the addresses in native storage order so the mounted archive only
    # needs the rows on this witness, without seeking for its off-route peers.
    graph, rows = reader.rows["neighbors.u32"], reader.rows["rows.u8"]
    selected = np.unique(np.r_[receivers, suppliers])
    rx, tx = np.searchsorted(selected, receivers), np.searchsorted(selected, suppliers)
    slots = steps[:, 2]
    require(np.all((slots >= 0) & (slots < 3)), "Invalid receiving slot")
    back = reader.rows["reverse.u8"][selected][rx, slots]
    require(np.all(back < 3), "Invalid peer slot")
    addresses = graph[selected]
    raw = rows[selected]
    left, right = raw[rx, 4+slots], raw[tx, 4+back]
    uint = raw[:, 8:14].copy().view("<u2")
    require(np.all(addresses[rx, slots] == suppliers) and np.all(addresses[tx, back] == receivers)
            and np.all(reader.rows["core-mask.u8"][selected]) and np.all(raw[:, 47] == 1)
            and np.all((raw[rx, 7] >> slots) & 1) and np.all((raw[tx, 7] >> back) & 1)
            and np.all(uint[rx, slots] > 0) and np.all(uint[rx, slots] == uint[tx, back])
            and np.all(left >> 4 == right >> 4) and np.all(left >> 4 <= 1)
            and np.all(left & 3 == (right >> 2) & 3) and np.all((left >> 2) & 3 == right & 3),
            "Route leaves enrolled, witnessed seam")
    n = len(receivers)+1
    return {"origin_offset": int(steps[-1, 3]), "origin_load": receipt["deepest_origin_load"],
            "central_receiving_slot": int(steps[0, 2]),
            "recorded_route_sha256": reader.manifest["files"][relative]["sha256"],
            "handoffs": len(receivers), "events": n, "comparable_pairs": n*(n-1)//2,
            "ordering_fraction": 1, "independent_dispatch": receipt["direct_signal_replay"]}


def slope(first, last):
    interval_ratio = last["span_versions"]/first["span_versions"]
    return math.log(last["open_diamond"]["events"]/first["open_diamond"]["events"])/math.log(interval_ratio)


def equal_radius_control(reader, arrivals):
    """Compare observed first arrivals at equal radii on the supplied equilateral chart."""
    chart = NativeChart(reader.key(reader.centre))
    keys = np.array(sorted(arrivals), dtype=np.uint64)
    delta = (chart.positions(keys)-chart.center).astype(np.int64)
    groups = defaultdict(list)
    for key, offset in zip(keys, delta, strict=True):
        version, slot, load = arrivals[int(key)]
        radius_squared = int(offset @ offset)
        groups[radius_squared, load].append((version, int(key), slot, offset.tolist()))
    repeated = [(max(rows)[0]-min(rows)[0], group, min(rows), max(rows))
                for group, rows in groups.items() if len(rows) > 1]
    difference, (radius_squared, load), early, late = max(repeated)

    def receipt(row):
        version, key, slot, relative = row
        return {"origin_offset": key, "relative_barycentric_vector": relative, "first_version": version,
                "receiving_slot": slot, "supplier_offset": reader.receipt["supplier_offsets_by_native_slot"][slot]}

    return {"groups_by_equal_squared_radius_and_preparation_load": len(groups), "groups_with_multiple_sources": len(repeated),
            "multiple_source_groups_with_different_arrival_versions": sum(d > 0 for d, *_ in repeated),
            "largest_difference_in_first_arrival_versions": difference, "squared_radius_in_native_chart_units": radius_squared,
            "sharp_load": load, "early": receipt(early), "late": receipt(late),
            "scope": "Tests the supplied native equilateral placement with common emission version and one isotropic range-to-arrival law without source-specific delays. The records compare versions and loads. The positions belong to the declared chart."}


def measure(archive, order_path):
    reader = RecordReader(archive, 7904)
    inner = RecordReader(archive, 3000)
    require(reader.receipt["base_seed"] == inner.receipt["base_seed"], "Different nested preparation")
    span = SPANS[-1]
    events, parents, indexes, arrivals = replay_cone(reader, span)
    witness = reader.receipt["deepest_origin_key_offset"]
    archived = reader.journal(span, witness=witness)
    tail_version, tail_slot, tail_load = archived.pop(witness)
    require(arrivals == archived == inner.journal(span), "Bounded comparison differs from archived journals")
    small_events, small_parents, _, small_arrivals = replay_cone(inner, span)
    require(arrivals == small_arrivals and [(reader.key(o), t) for o, t in events] ==
            [(inner.key(o), t) for o, t in small_events] and parents == small_parents,
            "Nested preparations disagree on productive dependencies")
    report = intervals(reader, SPANS, events, parents, indexes)
    bridge_path = HERE.parent / "observer_tests" / "causality" / "observer-past.json"
    bridge = json.loads(bridge_path.read_text())
    require(bridge["archive_sha256"] == inner.receipt["journal_file_sha256"],
            "Different source for independent short-prefix result")
    by_span = {entry["span_versions"]: entry for entry in report}
    for original in bridge["by_tip"]:
        recovered = by_span[original["tip_version"]]
        for scope, old in (("closed_diamond", "closed_interval_from_home_preparation"),
                           ("past_including_tip", "tip_past_including_tip")):
            prior = original[old]
            require(recovered[scope]["events"] == prior["events"] and
                    recovered[scope]["comparable_pairs"] == prior["strict_comparable_pairs"],
                    "Independent bounded read-from comparison differs")
    closure = reflexive_ancestry(parents)
    tip = indexes[reader.centre, span]
    in_past = [i for i in range(tip+1) if closure[tip] & (1 << i)]
    reindex = {i: j for j, i in enumerate(in_past)}
    order = {"release": RELEASE, "run_manifest_sha256": reader.manifest_digest,
             "address_base": reader.receipt["key_offset_base"], "tip_version": span,
             "events_owner_offset_and_journal_version": [
                 [reader.key(events[i][0]), events[i][1]] for i in in_past],
             "covering_edges_earlier_later_ids": [
                 [reindex[k], reindex[i]] for i in in_past for k in parents[i]]}
    encoded = (json.dumps(order, separators=(",", ":"))+"\n").encode()
    order_path.write_bytes(gzip.compress(encoded, mtime=0))

    stationary = [readiness_diamond(reader, reader.centre, reader.centre, steps)
                  for steps in PINNED_READINESS_SPANS]
    independent_readiness(reader, PINNED_READINESS_SPANS[0], stationary[0])
    tilt_steps = 48
    tilt_options = reader.ball(reader.centre, tilt_steps//4)
    # Pick widely separated stations from the boundary by fixed native key extrema.
    tilted_owners = sorted((o for o, d in tilt_options.items() if d == tilt_steps//4), key=reader.key)
    tilted = [readiness_diamond(reader, reader.centre, o, tilt_steps)
              for o in (tilted_owners[0], tilted_owners[len(tilted_owners)//2], tilted_owners[-1])]
    route = selected_route(reader)
    require((route["handoffs"], route["central_receiving_slot"], route["origin_load"]) ==
            (tail_version, tail_slot, tail_load), "Selected long route differs from the receiver's original entry")
    return {
        "release": RELEASE, "run": reader.name, "run_manifest_sha256": reader.manifest_digest,
        "nested_run": inner.name, "nested_run_manifest_sha256": inner.manifest_digest,
        "source_kernel_sha256": list(SOURCE_DIGESTS), "seed": reader.receipt["base_seed"],
        "centre_native_address": reader.receipt["observer_native_address"],
        "source_journal_sha256": reader.receipt["journal_file_sha256"],
        "nested_journal_sha256": inner.receipt["journal_file_sha256"],
        "full_material_sha256_registered_in_manifest": reader.input_names,
        "native_verification": "Compact receipts, route and whole NPZ streams verified by SHA-256. Partial native arrays read by bounded addressing. Enrolled edges corroborated by paired slot identities, service ranks and both endpoint material readings. Reconstructed productive orders agree on both acquisitions.",
        "witness_route_at_7904": route,
        "productive_order_description": "Each event is one local commit. Its direct edges cite its own preceding commit plus whichever earlier peer snapshots supplied a new tagged reading in lowest-slot priority. Source ancestry at noncentral stations is reconstructed on bounded bilaterally witnessed preparations. Every central first reading (address, version, port, initial load) is compared to both original archives. No equal-version comparisons are edges.",
        "productive_tip_version": span, "archived_central_firsts_matched_in_each_cut": len(arrivals),
        "independent_short_prefix_receipt_sha256": digest(bridge_path),
        "independent_short_prefix_spans_matched": [entry["tip_version"] for entry in bridge["by_tip"]],
        "productive_order_uncompressed_sha256": sha256(encoded).hexdigest(),
        "productive_intervals": report,
        "fixed_span_productive_intervals_ending_by_version_48": fixed_span_stability(
             events, closure, reader.centre, span),
        "equal_native_chart_radius_control": equal_radius_control(reader, arrivals),
        "full_consultation_order_description": "Retain every enrolled preceding-version consultation as an enabling dependency, even when it produces no individual new reading. Two commits separated by l versions are ordered if and only if l is positive and the enrolled graph distance is at most l. The equivalent distance and explicit ancestry counts agree at span 16.",
        "local_no_seal_certification": "Every included station is at most 128 enrolled hops from the centre. Its least hop distance to the 7,904-hop witness is therefore at least 7,776, beyond any local version used in this census.",
        "central_full_consultation_intervals": stationary, "tilted_full_consultation_intervals": tilted,
        "productive_open_diamond_slope_24_to_48": slope(report[3], report[5]),
        "consultation_open_diamond_slope_64_to_128": slope(stationary[3], stationary[5]),
        "flat_uniform_sprinkling_references": {"2+1": 8/35, "3+1": 1/10,
            "definition": "Strict comparable pairs divided by all unordered pairs of distinct events. These values use uniform event volume density on one contained Lorentzian Alexandrov interval. The native comparisons use journal versions and native station counts."},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    result = measure(args.archive, args.output / "causal-order.json.gz")
    (args.output / "causal.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
