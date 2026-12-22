"""Level-202 histories of the sharp, first-priority Interval Echo repair service."""

from ctypes import CDLL, c_int, c_uint
from hashlib import sha256
from pathlib import Path
import os
import subprocess
from time import perf_counter

import numpy as np
from numpy.ctypeslib import ndpointer

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology


SEED = 20261126
SEAMS = np.asarray(CELL_SEAMS, dtype=np.uint8)
SCHEMA = "oph.interval-echo.strict-lss202.v1"


def compile_kernel(path):
    compiler = os.environ.get("CXX", "c++")
    flags = ["-O3", "-std=c++17", "-shared", "-fPIC", "-Wno-deprecated-declarations"]
    if os.uname().sysname == "Linux":
        flags += ["-fopenmp"]
    root = os.environ.get("OPENSSL_ROOT_DIR")
    if root:
        flags += ["-I" + root + "/include", "-L" + root + "/lib"]
    subprocess.run([compiler, *flags, str(Path(__file__).with_name("kernel.cpp")),
                    "-o", str(path), "-lcrypto"], check=True)


def run_kernel(path, topology, radius, cutoff):
    active = np.flatnonzero(topology.distance <= radius + 1).astype(np.int32)
    core = np.flatnonzero(topology.distance[active] <= radius).astype(np.int32)
    rows = active[core]
    peers = topology.neighbors[rows]
    back = topology.reverse_slots[rows]
    if np.any(peers < 0):
        raise ValueError("A reported owner lacks its first-ring gateway")
    dense = np.full(len(topology.distance), -1, dtype=np.int32)
    dense[active] = np.arange(len(active), dtype=np.int32)
    neighbors = dense[peers]
    if np.any(neighbors < 0):
        raise ValueError("A gateway leaves the first-ring input")
    gateways = topology.ports[rows] | (topology.ports[peers, back] << 4)
    suffixes = topology.address_suffixes[active]
    base = int(topology.meta["address_base"])
    width = len(str(base))
    # Fixed-width decimal labels preserve the byte-exact wide SHA-256 keys.
    addresses = np.fromiter(
        (str(base + int.from_bytes(suffix, "big")).encode("ascii") for suffix in suffixes),
        dtype=f"S{width}", count=len(active),
    ).view(np.uint8)
    if np.any(addresses.reshape(-1, width)[:, -1] == 0):
        raise ValueError("The cut mixes decimal address widths")
    if len(str(base + int.from_bytes(suffixes[-1], "big"))) != width:
        raise ValueError("The cut exceeds the decimal address width")

    kernel = CDLL(str(path.resolve()))
    integers = ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    octets = ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
    words = ndpointer(dtype=np.uint16, flags="C_CONTIGUOUS")
    kernel.intervals_initial.argtypes = [c_int, octets, c_int, words]
    kernel.intervals_initial.restype = None
    kernel.intervals_history.argtypes = [
        c_int, octets, c_int, integers, integers, octets, octets, words,
        c_uint, words, octets,
    ]
    kernel.intervals_history.restype = None
    masks = np.empty(len(active), dtype="<u2")
    rounds = np.empty((len(core), 12), dtype="<u2")
    partners = np.empty((len(core), 12), dtype=np.uint8)
    kernel.intervals_initial(len(active), addresses, width, masks)
    kernel.intervals_history(len(core), addresses, width, core, neighbors,
                             gateways, SEAMS, masks, cutoff, rounds, partners)
    arrays = {
        "owner_suffixes": suffixes[core],
        "initial_masks": masks[core],
        "rounds": rounds,
        "partners": partners,
        "gateway_suffixes": suffixes[neighbors],
        "gateway_ports": gateways,
        "gateway_initial": ((masks[neighbors] >> (gateways >> 4)) & 1).astype(np.uint8),
    }
    return arrays, core, neighbors


def replay(owner, peers, links, cutoff):
    """Round-by-round oracle using full addresses and direct hashlib draws."""
    def draw(address, role, tick):
        key = f"oph.strict.wide.v1/{SEED}/{address}/{role}/{tick}".encode("ascii")
        return int.from_bytes(sha256(key).digest()[:8], "big")

    mask = draw(owner, "initial", 0) & 4095
    rounds = [0] * 12
    partners = [15] * 12
    pending = {}
    for peer, link in zip(peers, links, strict=True):
        p, q = int(link) & 15, int(link) >> 4
        if ((mask >> p) ^ (draw(peer, "initial", 0) >> q)) & 1:
            pending[p] = (owner, 32 + p) if owner < peer else (peer, 32 + q)
    for tick in range(1, cutoff + 1):
        ready = [(rank, a, b) for rank, (a, b) in enumerate(CELL_SEAMS)
                 if not (rounds[a] or rounds[b]) and ((mask >> a) ^ (mask >> b)) & 1]
        if not pending and not ready:
            break
        occupied = set(pending)
        for p, (anchor, slot) in list(pending.items()):
            if draw(anchor, slot, tick) & 3 == 0:
                rounds[p], partners[p] = tick, 12
                del pending[p]
        for rank, a, b in ready:
            enabled = a not in occupied and b not in occupied
            occupied.update((a, b))
            if enabled and draw(owner, rank, tick) & 3 == 0:
                rounds[a] = rounds[b] = tick
                partners[a], partners[b] = b, a
    return mask, rounds, partners


def verify(arrays, core, neighbors, base, center_row, cutoff):
    masks, rounds, partners = (arrays[key] for key in ("initial_masks", "rounds", "partners"))
    residual_internal = residual_gateways = internal_ends = gateway_ends = boundary_ends = 0
    signed_boundary = 0
    dense = np.full(max(int(core[-1]), int(neighbors.max())) + 1, -1, dtype=np.int32)
    dense[core] = np.arange(len(core), dtype=np.int32)
    for start in range(0, len(core), 200000):
        sl = slice(start, start + 200000)
        words, t, mate = masks[sl], rounds[sl], partners[sl]
        initial = (words[:, None] >> np.arange(12, dtype=np.uint16)) & 1
        a, b = SEAMS.T
        residual_internal += np.count_nonzero((~(t[:, a] > 0)) & (~(t[:, b] > 0))
                                             & (initial[:, a] != initial[:, b]))
        if np.any((mate == 15) != (t == 0)) or np.any(t > cutoff):
            raise ValueError("Invalid per-port repair record")
        i, p = np.nonzero(mate < 12)
        q = mate[i, p]
        if (np.any(mate[i, q] != p) or np.any(t[i, p] != t[i, q])
                or np.any(initial[i, p] == initial[i, q])
                or not np.isin(12 * p + q, np.r_[12*a+b, 12*b+a]).all()):
            raise ValueError("Internal writes disagree at their endpoints")
        internal_ends += len(i)

        peer_rows = dense[neighbors[sl]]
        gateway = arrays["gateway_ports"][sl]
        i = np.arange(len(t))[:, None]
        p, q = gateway & 15, gateway >> 4
        gt = np.where(mate[i, p] == 12, t[i, p], 0)
        ready = initial[i, p] != arrays["gateway_initial"][sl]
        if np.any((gt != 0) & ~ready) or np.count_nonzero(gt) != np.count_nonzero(mate == 12):
            raise ValueError("Invalid external write")
        # First priority forbids an internal write at either initially ready gateway port.
        if np.any(ready & (t[i, p] != gt)):
            raise ValueError("An initially ready gateway lost priority")
        present = peer_rows >= 0
        peer = peer_rows[present]
        remote = np.where(partners[peer, q[present]] == 12, rounds[peer, q[present]], 0)
        if np.any(gt[present] != remote):
            raise ValueError("The two archived owners disagree about a shared write")
        residual_gateways += np.count_nonzero(ready & (gt == 0))
        gateway_ends += np.count_nonzero(gt)
        crossed = (gt != 0) & ~present
        boundary_ends += np.count_nonzero(crossed)
        signed_boundary += int((1 - 2 * initial[i, p][crossed].astype(np.int8)).sum())

    if internal_ends % 2 or (gateway_ends - boundary_ends) % 2:
        raise ValueError("A counted shared write lacks an endpoint")
    sample = sorted({center_row, *np.linspace(0, len(core) - 1, min(129, len(core)), dtype=int)})
    for i in sample:
        owner = base + int.from_bytes(arrays["owner_suffixes"][i], "big")
        peers = [base + int.from_bytes(value, "big") for value in arrays["gateway_suffixes"][i]]
        mask, expected_rounds, expected_mates = replay(owner, peers, arrays["gateway_ports"][i], cutoff)
        if mask != masks[i] or expected_rounds != rounds[i].tolist() or expected_mates != partners[i].tolist():
            raise ValueError(f"Independent round replay disagrees at owner {owner}")
    return {
        "observed_internal_writes": internal_ends // 2,
        "observed_two_owner_gateway_writes": int((gateway_ends - boundary_ends) // 2),
        "observed_writes_to_halo": int(boundary_ends),
        "core_load_change_from_gateway_records": signed_boundary,
        "remaining_ready_internal_seams": int(residual_internal),
        "remaining_ready_gateway_endpoints": int(residual_gateways),
        "last_reported_write_round": int(rounds.max()),
        "independent_round_replay_owners": len(sample),
    }


def execute(topology_path, output, *, radius, cutoff, expected_topology=None):
    start = perf_counter()
    topology = Topology.load(topology_path)
    digest = topology.digest()
    if expected_topology is not None and digest != expected_topology:
        raise ValueError("Topological carrier digest differs from the fixed input")
    if not 0 <= radius < topology.meta["radius"] or not 1 <= cutoff < 65535:
        raise ValueError("The requested core needs a one-ring carrier and a uint16 cutoff")
    output.mkdir(parents=True, exist_ok=True)
    library = output / "strict-kernel.so"
    compile_kernel(library)
    kernel_start = perf_counter()
    arrays, core, neighbors = run_kernel(library, topology, radius, cutoff)
    elapsed = perf_counter() - kernel_start
    base = int(topology.meta["address_base"])
    center = int(topology.meta["center"])
    encoded = (center - base).to_bytes(arrays["owner_suffixes"].shape[1], "big")
    center_row = int(np.flatnonzero(np.all(arrays["owner_suffixes"] == np.frombuffer(encoded, np.uint8), axis=1))[0])
    receipt = verify(arrays, core, neighbors, base, center_row, cutoff)
    return arrays, {
        "schema": SCHEMA,
        "law": "Interval Echo, strict sharp-load repair service",
        "preparation": "Independent sharp extreme loads from the registered wide address draws",
        "offer_probability": "1/4",
        "seed": SEED,
        "level": 202,
        "center": str(center),
        "radius": radius,
        "core_owners": len(core),
        "causal_halo_rings": 1,
        "sweeps": cutoff,
        "address_base": str(base),
        "suffix_width": arrays["owner_suffixes"].shape[1],
        "topology_digest": digest,
        "kernel_sha256": sha256(library.read_bytes()).hexdigest(),
        "records_sha256": {name: sha256(memoryview(value).cast("B")).hexdigest()
                           for name, value in arrays.items()},
        "kernel_and_preparation_seconds": elapsed,
        "verified_seconds": perf_counter() - start,
        **receipt,
    }
