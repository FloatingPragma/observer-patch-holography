"""Reopen the six registered enclosure graphs and their original collider meter banks."""
import argparse
from dataclasses import dataclass
from functools import cached_property, lru_cache
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import laplacian, shortest_path
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS
from tools.strict_json import loads
from ...receipts import matches
from .source_wiring import original_appointments


HERE = Path(__file__).parent
RECORDS = HERE / "source-records.json.gz"
REVISION = "a08d3f44a9f9a5b7c048dfb73780d8423566e2f6"
PINS = {
    "compact-cells.json": "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413",
    "compact-exchange-audit.json": "baea1e8e14209018c383a418ccd75e11d5eb570649bc29db4dfe54a194e92235",
    "compact-enclosure.json": "769ccf38ce0630ded18beb5a7de03f093ba3298ea836465a172813405054a2ab",
}
DIGEST = "f877d7a1a50a7f16034e72bb1be97b5701f5811d0dde6790097733e9fd4e8b27"
KINDS = ("compact-inside", "compact-outside", "bright-outward", "bright-inward")
SHOTS = 32768


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def acquire(checkout):
    """Keep local chart addresses, port frames, actual seams and every enclosure reading."""
    data = {}
    for name, digest in PINS.items():
        raw = (checkout / "docs/LSS/data" / name).read_bytes().replace(b"\r\n", b"\n")
        require(sha256(raw).hexdigest() == digest, f"Changed collider input {name}")
        data[name] = loads(raw.decode("utf-8"))
    cells, cert, archive = (data[key] for key in PINS)
    require(cells["internal"] == cert["edges"] and archive["inputs"] ==
            {name: PINS[name] for name in ("compact-cells.json", "compact-exchange-audit.json")},
            "The graphs, compact modes and readings have different ancestry")
    frames = [{"mouths": row["mouths_by_slot"], "basis": row["basis_columns"]} for row in cert["frames"]]
    indices = {tuple(row["mouths"]): i for i, row in enumerate(frames)}
    cases = []
    records = original_appointments(checkout / "docs/LSS/data", cells["cases"])
    for f, service in zip(cells["cases"], records, strict=True):
        sites = [[s["offset"], s["ring"], indices[tuple(s["mouths"])]] for s in f["cells"]]
        cases.append({"board": f["board"], "footprint": f["id"], "cells": sites,
                      "gateways": f["gateways"], "archive_sha256": f["archive_sha256"], "service": service})
    return {"revision": REVISION, "internal": cells["internal"], "frames": frames,
            "cases": cases, "enclosure": archive}


@lru_cache(maxsize=1)
def deposit():
    raw = gzip.decompress(RECORDS.read_bytes())
    require(sha256(raw).hexdigest() == DIGEST, "Enclosure source deposit differs")
    data = loads(raw.decode("utf-8"))
    require(data["revision"] == REVISION and
            sha256(canonical(data["enclosure"])).hexdigest() == PINS["compact-enclosure.json"],
            "Archived readings differ from the collider release")
    return data


@dataclass(frozen=True)
class Fixture:
    board: str
    footprint: int
    cells: tuple[int, ...]
    rings: tuple[int, ...]
    mouths: tuple[tuple[int, int, int], ...]
    basis: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]
    gateways: tuple[tuple[int, int, int, int], ...]
    internal: tuple[tuple[int, int], ...]
    service: tuple[tuple[int, int, int, int, int], ...]  # Two votes, rank, two decision bytes.

    @property
    def columns(self):
        return tuple(v[0] for v in self.basis)

    @property
    def outside(self):
        return self.rings.index(3)

    @cached_property
    def edges(self):
        return (tuple((12*i+a, 12*i+b) for i in range(len(self.cells)) for a, b in self.internal)
                + tuple((12*i+a, 12*j+b) for i, a, j, b in self.gateways))

    @cached_property
    def cuts(self):
        pairs = []
        for i, a, j, b in self.gateways:
            if (self.rings[i] <= 1) != (self.rings[j] <= 1):
                u, v = 12*i+a, 12*j+b
                pairs.append((u, v) if self.rings[i] <= 1 else (v, u))
        return tuple(pairs)

    def address(self, port):
        return self.cells[port//12], port % 12


def geometry(data):
    internal = tuple(map(tuple, data["internal"]))
    require(len(internal) == 30 and set(internal) == set(CELL_SEAMS), "Changed OPH internal seams")
    frames = data["frames"]
    result = []
    for case, booking in zip(data["cases"], data["enclosure"]["fixtures"], strict=True):
        ids, rings, indices = zip(*case["cells"], strict=True)
        f = Fixture(case["board"], case["footprint"], ids, rings,
                    tuple(tuple(frames[i]["mouths"]) for i in indices),
                    tuple(tuple(map(tuple, frames[i]["basis"])) for i in indices),
                    tuple(map(tuple, case["gateways"])), internal, tuple(map(tuple, case["service"])))
        require(len(f.cells) == len(set(f.cells)) == 46 and len(f.gateways) == len(f.service) == 57,
                "Incomplete radius-five wiring")
        graph = np.zeros((len(f.cells), len(f.cells)), dtype=int)
        attached = set()
        for i, a, j, b in f.gateways:
            require(i != j and a in f.mouths[i] and b in f.mouths[j] and
                    (i,a) not in attached and (j,b) not in attached and not graph[i,j],
                    "Unregistered or repeated gateway")
            attached.update(((i,a),(j,b)))
            graph[i,j] = graph[j,i] = 1
        require(np.array_equal(shortest_path(graph, indices=0, unweighted=True), f.rings),
                "Native rings disagree with the registered gateways")
        expected = {"footprint": f.footprint, "board": f.board, "center": f.cells[0],
                    "outer_dark": f.cells[f.outside], "shell_cells": [v for v,r in zip(f.cells,f.rings) if r in (1,2)],
                    "cut_edges": [[*f.address(a), *f.address(b)] for a,b in f.cuts]}
        require(expected == booking and len(f.cuts) == 6, "Enclosure lookup changed the source or a reader")
        result.append(f)
    require(len(result) == len({(f.board, f.footprint) for f in result}) == 6, "Missing enclosure fixture")
    return tuple(result)


@lru_cache(maxsize=1)
def fixtures():
    return geometry(deposit())


def graph_instruments(f):
    a, b = np.array(f.edges).T
    adjacency = coo_matrix((np.ones(len(a)*2), (np.r_[a,b], np.r_[b,a])),
                           shape=(len(f.cells)*12,)*2)
    h = (laplacian(adjacency)*0.5).tocsr()
    # The released energy meter measures a matching of disjoint seams on each copy.
    groups = []
    seen = [set() for _ in range(h.shape[0])]
    for k, (u, v) in enumerate(f.edges):
        used = seen[u] | seen[v]
        g = next(i for i in range(len(groups)+1) if i not in used)
        if g == len(groups):
            groups.append([])
        groups[g].append(k)
        seen[u].add(g)
        seen[v].add(g)
    return h, groups


def incoming(f, kind):
    state = np.zeros(12*len(f.cells), dtype=complex)
    if kind in KINDS[:2]:
        i = 0 if kind == "compact-inside" else f.outside
        state[12*i:12*(i+1)] = np.array(f.columns[i])/2
    else:
        require(kind in KINDS[2:], "Unknown enclosure preparation")
        u, v = f.cuts[0]
        state[u] = 1/sqrt(2)
        state[v] = (1j if kind == "bright-outward" else -1j)/sqrt(2)
    return state


def compare(counts, probabilities, *, rng=None, binary=False):
    """Include the complement of each current and full-shell survey."""
    counts = np.asarray(counts)
    p = np.asarray(probabilities)
    require(counts.shape == p.shape and counts.dtype.kind in "iu" and
            counts.min() >= 0 and counts.sum() == SHOTS, "Incomplete detector bank")
    require(p.min() >= -1e-12 and abs(p.sum()-1) < 1e-11, "Incomplete predicted distribution")
    discrepancy = np.abs(counts/SHOTS - p).max()
    require(discrepancy <= sqrt(log(2*100000/.01)/(2*SHOTS)), "Archive rejects the detector law")
    if rng is not None:
        p = np.clip(p, 0, 1)
        if binary:
            require(rng.binomial(SHOTS, p[0]) == counts[0], "Seeded binary reading differs")
        else:
            require(np.array_equal(rng.multinomial(SHOTS, p/p.sum()), counts),
                    "Seeded multi-outcome reading differs")
    return discrepancy


def audit_run(f, h, groups, kind, run, replay=False):
    require((run["board"], run["footprint"], run["kind"]) == (f.board, f.footprint, kind),
            "Meter bank attached to a different source")
    state = incoming(f, kind)
    compact = kind in KINDS[:2]
    if compact:
        require(np.array_equal(h@state, 3*state) and np.vdot(state,state)==1,
                "The source fails the exchange eigenmode condition")
    inside = np.repeat(np.array(f.rings) <= 1, 12)
    shell = np.repeat(np.isin(f.rings, [1,2]), 12)
    cuts = np.array(f.cuts)
    a, b = cuts.T
    max_error = 0.
    address = f"native-enclosure-v1/{f.board}/{f.footprint}/{kind}"
    seed = int.from_bytes(sha256(address.encode()).digest()[:8], "little")
    require(str(seed) == run["seed_uint64"], "Seed belongs to a different source")
    rng = np.random.Generator(np.random.PCG64(seed)) if replay else None
    waves = expm_multiply(-1j*h, state, start=0, stop=1, num=9)
    for k, (wave, reading) in enumerate(zip(waves, run["journal"], strict=True)):
        require(reading["time"] == k/8, "Unexpected sampling exposure")
        occupancies = np.abs(wave)**2
        region = occupancies[inside].sum()
        charges = reading["shell_port_clicks"]
        region_count = reading["region_clicks"]
        # J has eigenvalues ±1/2 on the two crossing ports and 0 elsewhere.
        rates = np.abs(wave[a] - 1j*wave[b])**2/2, np.abs(wave[a] + 1j*wave[b])**2/2
        for hits, (plus, minus) in zip(reading["cut_plus_minus"], zip(*rates,strict=True), strict=True):
            max_error = max(max_error, compare([*hits, SHOTS-sum(hits)], [plus, minus, 1-plus-minus], rng=rng))
        max_error = max(max_error, compare([*charges, SHOTS-sum(charges)],
                                           np.r_[occupancies[shell], 1-occupancies[shell].sum()], rng=rng),
                        compare([region_count, SHOTS-region_count], [region, 1-region], rng=rng, binary=True))
        derivative = 2*np.vdot(wave[inside], (-1j*(h@wave))[inside]).real
        require(abs(derivative + (rates[0]-rates[1]).sum()/2) < 1e-11, "Flux fails stock continuity")
        if compact:
            require(sum(charges) == 0 and not np.any(reading["cut_plus_minus"]) and
                    region_count == (SHOTS if kind == "compact-inside" else 0),
                    "A compact source reached the shell or changed its interior occupation")
        elif k == 0:
            signed = [SHOTS,0] if kind == "bright-outward" else [0,SHOTS]
            require(reading["cut_plus_minus"][0] == signed, "Reference current sign reversed")
    a, b = np.array(f.edges).T
    hits = run["work_counts"]
    expected = np.abs(waves[-1, a]-waves[-1, b])**2/2
    for count, group in zip(hits, groups, strict=True):
        p = expected[group].sum()
        max_error = max(max_error, compare([count, SHOTS-count], [p, 1-p], rng=rng, binary=True))
    energy = sum(hits)/SHOTS
    require(run["work"] == energy and run["work_interval"][0] <= expected.sum() <= run["work_interval"][1],
            "The measured exchange energy disagrees with the seam banks")
    return float(max_error)


def audit(data, replay=False):
    archive = data["enclosure"]
    runs = iter(archive["runs"])
    settings = 0
    max_error = 0.
    bright = []
    classes = {0:0, 1:0, 3:0}
    for f in geometry(data):
        h, groups = graph_instruments(f)
        arm_counts = {}
        for kind in KINDS:
            run = next(runs)
            max_error = max(max_error, audit_run(f, h, groups, kind, run, replay))
            settings += len(run["journal"])*(2+len(f.cuts)) + len(groups)
            arm_counts[kind] = run["journal"][2]["region_clicks"]
        bright.append(arm_counts["bright-inward"] - arm_counts["bright-outward"])
        for _, _, _, decision, _ in f.service:
            classes[decision >> 4] += 1
    require(next(runs, None) is None and len(archive["runs"]) == archive["trials"] == 24 and
            settings == archive["settings"] == 1896 and archive["shots_per_meter"] == SHOTS and
            settings*SHOTS == archive["independent_preparations"] and min(bright)>0, "Incomplete enclosure survey")
    return {"settings": settings, "copies": settings*SHOTS,
            "native_appointments": {"quiet": classes[0], "strict": classes[1], "refused": classes[3]},
            "compact_arms_shell_stock_clicks": 0, "compact_arms_signed_current_clicks": 0,
            "maximum_probability_error": round(max_error, 8),
            "bright_inward_minus_outward_interior_counts_at_quarter_exposure": bright}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, help="Re-extract the sources from the pinned collider checkout")
    parser.add_argument("--verify", action="store_true", help="Verify the registered enclosure source and meters")
    args = parser.parse_args()
    data = deposit()
    if args.collider:
        require(canonical(acquire(args.collider)) == canonical(data),
                "Regenerated enclosure projection differs from its deposit")
    result = audit(data, replay=bool(args.collider))
    if args.verify:
        require(matches(HERE/"source.json", result), "Different enclosure audit receipt")
        print(f"Verified {result['settings']} original enclosure settings and 342 native gateways")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
