"""Census protected-sector contacts on every reported owner of a formation slice."""

import argparse
from collections import Counter, deque
import ctypes as C
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import (
    ARRAYS,
    Topology,
)


PORT_NEIGHBORS = tuple(
    tuple(q if p == port else p for p, q in law.LABELLING if port in (p, q))
    for port in range(12)
)
GATE_FIELDS = (
    "matched_gateway_endpoints",
    "local_connections_between_matched_endpoints",
    "matched_gateways",
    "interowner_components",
    "independent_interowner_cycles",
    "largest_component_gateway_endpoints",
)
MISSING = 4096


def connected_masks():
    table = np.zeros((4096, 12), dtype=np.uint16)
    for word in range(4096):
        for port in range(12):
            if table[word, port]:
                continue
            sector = (word >> port) & 1
            seen = {port}
            frontier = [port]
            for current in frontier:
                for other in PORT_NEIGHBORS[current]:
                    if other not in seen and (word >> other) & 1 == sector:
                        seen.add(other)
                        frontier.append(other)
            mask = sum(1 << member for member in seen)
            for member in seen:
                table[word, member] = mask
    return table


def read_inputs(topology_path, words_path, run):
    with np.load(topology_path, allow_pickle=False) as source:
        topology = Topology(
            json.loads(source["metadata"].tobytes()),
            **{name: source[name] for name in ARRAYS},
        )
        if (
            topology.digest() != source["digest"].item()
            or source["digest"].item() != run["topology_digest"]
        ):
            raise ValueError("Topology digest differs from the archived run")
    if (topology.meta["level"], topology.meta["center"], topology.meta["radius"]) != (
        202,
        run["center"],
        run["halo_radius"],
    ):
        raise ValueError("Topology addresses a different region")
    sector_words = np.memmap(words_path, dtype="<u2", mode="r")
    if (
        len(sector_words) != run["core_owners"]
        or sector_words.max() >= MISSING
        or sha256(memoryview(sector_words).cast("B")).hexdigest()
        != run["records_sha256"]["words"]
    ):
        raise ValueError("Sector words differ from the recorded preparation")

    # Rebuild the exact archived ordering of full addresses from the compressed
    # topology labels without loading, or downloading, the full address array.
    core = topology.distance <= run["radius"]
    if np.count_nonzero(core) != len(sector_words):
        raise ValueError("Wrong number of reported owners in topology")
    width = topology.address_suffixes.shape[1]
    base = int(topology.meta["address_base"]).to_bytes(52, "big")
    if any(base[52 - width :]):
        raise ValueError("Topology owner addresses do not have an aligned base")
    prefix = np.frombuffer(base[: 52 - width], dtype=np.uint8)
    address_digest = sha256()
    for start in range(0, len(core), 2**18):
        view = slice(start, start + 2**18)
        packed = topology.address_suffixes[view][core[view]]
        if not len(packed):
            continue
        addresses = np.empty((len(packed), 52), dtype=np.uint8)
        addresses[:, : 52 - width] = prefix
        addresses[:, 52 - width :] = packed
        address_digest.update(memoryview(addresses).cast("B"))
    if address_digest.hexdigest() != run["records_sha256"]["owner_bytes"]:
        raise ValueError("Core topology and recorded owner order differ")
    words = np.full(len(core), MISSING, dtype=np.uint16)
    words[core] = sector_words
    return topology, words, np.bincount(sector_words, minlength=4096)


def load_counter(directory):
    shared = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    lib = Path(directory) / "scan.so"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-O3",
            "-std=c++17",
            shared,
            "-fPIC",
            str(Path(__file__).with_name("scan.cpp")),
            "-o",
            str(lib),
        ],
        check=True,
    )
    counter = C.CDLL(str(lib)).scan_gates
    counter.argtypes = [
        C.c_uint32,
        *([C.c_void_p] * 5),
        C.c_uint32,
        C.c_void_p,
        C.c_void_p,
        C.c_uint32,
    ]
    counter.restype = C.c_int
    return counter


class PortGraph:
    def __init__(self, topology, words):
        self.topology = topology
        self.words = words
        self.base = int(topology.meta["address_base"])

    def address(self, owner):
        return str(
            self.base + int.from_bytes(self.topology.address_suffixes[owner], "big")
        )

    def steps(self, node, sector):
        owner, port = node
        word = int(self.words[owner])
        for other in PORT_NEIGHBORS[port]:
            if (word >> other) & 1 == sector:
                yield owner, other
        for slot, gate in enumerate(self.topology.ports[owner]):
            if gate != port:
                continue
            peer = int(self.topology.neighbors[owner, slot])
            if peer < 0 or self.words[peer] == MISSING:
                continue
            back = self.topology.reverse_slots[owner, slot]
            other = int(self.topology.ports[peer, back])
            if (int(self.words[peer]) >> other) & 1 == sector:
                yield peer, other

    def gateway(self, index):
        owner, slot = divmod(index, 3)
        peer = int(self.topology.neighbors[owner, slot])
        back = self.topology.reverse_slots[owner, slot]
        return (owner, int(self.topology.ports[owner, slot])), (
            peer,
            int(self.topology.ports[peer, back]),
        )

    def component(self, first, sector, cut=None, last=None):
        visited = {first: None}
        frontier = deque([first])
        while frontier:
            node = frontier.popleft()
            if node == last:
                break
            for other in self.steps(node, sector):
                if other not in visited and (node, other) != cut:
                    visited[other] = node
                    frontier.append(other)
        return visited

    def cycle(self, index, sector):
        first, last = self.gateway(index)
        visited = self.component(first, sector, cut=(first, last), last=last)
        if last not in visited:
            raise ArithmeticError(
                "Native-port replay failed to close the reported cycle"
            )
        cycle = [last]
        while cycle[-1] != first:
            cycle.append(visited[cycle[-1]])
        cycle.reverse()
        hops = sum(a[0] != b[0] for a, b in zip(cycle, cycle[1:] + cycle[:1]))
        return {"gateway_hops": hops, "route": [[self.address(o), p] for o, p in cycle]}


def count_gates(counter, graph, connected, sector):
    topology = graph.topology
    totals = np.zeros(7, dtype=np.uint64)
    witnesses = np.full(2**16, -1, dtype=np.int32)
    arrays = (
        graph.words,
        topology.neighbors,
        topology.reverse_slots,
        topology.ports,
        connected,
    )
    error = counter(
        len(graph.words),
        *[a.ctypes.data for a in arrays],
        sector,
        totals.ctypes.data,
        witnesses.ctypes.data,
        len(witnesses),
    )
    if error:
        raise ArithmeticError(f"Native graph census failed with code {error}")
    records = dict(zip(GATE_FIELDS, map(int, totals[:6]), strict=True))
    if totals[5]:
        index = int(totals[6])
        origin, _ = graph.gateway(index)
        component = graph.component(origin, sector)
        endpoints = sum(
            other[0] != node[0]
            for node in component
            for other in graph.steps(node, sector)
        )
        if endpoints != totals[5]:
            raise ArithmeticError(
                "Explicit port graph disagrees on the largest gateway component"
            )
        records["largest_component_owners"] = len({owner for owner, _ in component})
        records["upper_bound_on_owners_in_any_component"] = int(totals[5]) // 2 + 1
        records["largest_component_observed_ports"] = len(component)
        records["largest_component_anchor"] = [graph.address(origin[0]), origin[1]]
    routes = [graph.cycle(int(index), sector) for index in witnesses if index >= 0]
    records["independently_reconstructed_cycle_count"] = len(routes)
    records["reconstructed_routes_by_gateway_hops"] = dict(
        sorted(Counter(item["gateway_hops"] for item in routes).items())
    )
    if routes:
        records["cycle"] = max(
            routes, key=lambda item: (item["gateway_hops"], len(item["route"]))
        )
    even = [item for item in routes if len(item["route"]) % 2 == 0]
    if even:
        records["even_cycle"] = max(
            even, key=lambda item: (item["gateway_hops"], len(item["route"]))
        )
    return records


def count_marked(graph, connected, histogram):
    mark = np.full(MISSING + 1, -1, dtype=np.int8)
    mark[1 << np.arange(12)] = np.arange(12)
    topology = graph.topology
    counts = np.zeros((2, 4), dtype=np.int64)
    neighbors_of_mark = [sum(1 << q for q in ports) for ports in PORT_NEIGHBORS]
    witnesses = {}
    for owner in np.flatnonzero(mark[graph.words] >= 0):
        word = int(graph.words[owner])
        position = int(mark[word])
        p = topology.ports[owner]
        options = []
        for slot, local in enumerate(p):
            peer = int(topology.neighbors[owner, slot])
            if local == position or peer < 0 or graph.words[peer] == MISSING:
                continue
            remote = topology.ports[peer, topology.reverse_slots[owner, slot]]
            if (int(graph.words[peer]) >> int(remote)) & 1:
                continue
            if connected[word, local] & neighbors_of_mark[position]:
                options.append((slot, peer, int(local), int(remote)))
        gateway_mark = int(position in p)
        counts[gateway_mark, len(options)] += 1
        if len(options) >= 2 and str(position) not in witnesses:
            witnesses[str(position)] = {
                "owner": graph.address(owner),
                "marked_port": position,
                "collectors": [
                    [slot, graph.address(peer), local, remote]
                    for slot, peer, local, remote in options
                ],
            }
    if counts.sum() != histogram[1 << np.arange(12)].sum():
        raise ArithmeticError("Singleton population does not match the sector census")
    return {
        "singleton_owners_by_marked_port": histogram[1 << np.arange(12)].tolist(),
        "interior_mark_by_accessible_clear_gateways": counts[0].tolist(),
        "gateway_mark_by_accessible_clear_gateways": counts[1].tolist(),
        "two_gateway_witnesses_by_marked_port": witnesses,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("sector_words", type=Path)
    parser.add_argument("receipt", type=Path, help="Formation run or AWS receipt JSON")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    receipt = json.loads(args.receipt.read_bytes())
    run = receipt["archive"]["run"] if "archive" in receipt else receipt
    topology, words, histogram = read_inputs(args.topology, args.sector_words, run)
    graph = PortGraph(topology, words)
    connected = connected_masks()
    with TemporaryDirectory() as directory:
        counter = load_counter(directory)
        routes = {
            str(sector): count_gates(counter, graph, connected, sector)
            for sector in (0, 1)
        }
    data = {
        "source": {
            key: run[key]
            for key in (
                "level",
                "center",
                "radius",
                "sweeps",
                "core_owners",
                "topology_digest",
            )
        },
        "record_digests_verified": {
            key: run["records_sha256"][key] for key in ("words", "owner_bytes")
        },
        "sector_patterns_observed": int(np.count_nonzero(histogram)),
        "all_clear_owners": int(histogram[0]),
        "all_marked_owners": int(histogram[-1]),
        "matched_sector_graphs": routes,
        "single_marks": count_marked(graph, connected, histogram),
    }
    with args.output.open("x") as file:
        json.dump(data, file, indent=2)
        file.write("\n")


if __name__ == "__main__":
    main()
