"""Complete small spheres, the signed detector tables and the published random draws."""

import gzip
import json
from functools import cache
from hashlib import sha256
from pathlib import Path

import networkx as nx
import numpy as np

from .journal import native_inputs

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
TABLES = HERE / "tables"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
MANIFEST = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations/level1/manifest.json"
)
DIGEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
ARCHIVE = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
# Electric byte of a gateway without a recorded value.
ABSENT = -128


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def random_words(seed, ids, stream):
    """The published unsigned 64-bit stream at each supplied address."""

    def mix(x):
        x = (x ^ (x >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> 27)) * np.uint64(0x94D049BB133111EB)
        return x ^ (x >> 31)

    salt = np.uint64(seed) ^ mix(ids.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15))
    code = np.array([0xD1B54A32D192ED03 + stream], dtype=np.uint64)
    return mix(salt ^ mix(code))


def choices(seed, ids, stream, bound):
    """A bounded draw at each address, including rejection and retry."""
    out = np.empty(len(ids), dtype=np.uint64)
    remaining = np.arange(len(ids))
    seeds = np.asarray(seed, dtype=np.uint64)
    while len(remaining):
        words = random_words(seeds[remaining] if seeds.ndim else seeds, ids[remaining], stream)
        keep = words >= (2**64 % bound)
        out[remaining[keep]] = words[keep] % bound
        remaining = remaining[~keep]
        stream += 4096
    return out


@cache
def contract():
    """Names of the 157 trials and 24 analyzers, with the digest of the tables."""
    return json.loads((TABLES / "table-contract.json").read_bytes())


@cache
def table():
    """Read the shared signed chart, pulse probabilities and held pair correlations."""
    data = gzip.decompress((TABLES / "tables.bin.gz").read_bytes())
    if sha256(data).hexdigest() != contract()["tables_sha256"]:
        raise ValueError("Detector charts do not match the table contract")
    layout = np.dtype(
        [
            ("magic", "S8"),
            ("frame", "u1", (12,) * 4),
            ("product", "u1", (60, 60)),
            ("inverse", "u1", 60),
            ("length", "u1", 120),
            ("permutation", "u1", (120, 12)),
            ("code", "<f8", (120, 157, 24, 2)),
            ("pair", "<f8", (120, 157, 3, 3, 2)),
        ]
    )
    return np.frombuffer(data, dtype=layout)[0]


def check_chart(mounted=False):
    """Verify both ends of the two live bridges on the complete Level 1 sphere."""
    path = RUNS / f"level1-seed{SEED}.npz"
    if digest(path) != ARCHIVE:
        raise ValueError("Wrong Level 1 archive")
    if mounted:
        if digest(MANIFEST) != DIGEST:
            raise ValueError("Wrong mounted manifest")
        m = json.loads(MANIFEST.read_bytes())
        if (
            m["release"] != RELEASE
            or m["seed"] != SEED
            or m["files"]["level1/" + path.name]["sha256"] != ARCHIVE
            or digest(MANIFEST.parent / path.name) != ARCHIVE
        ):
            raise ValueError("Mounted sphere does not agree with the deposited wiring")

    with np.load(path, allow_pickle=False) as data:
        raw = data["primary_rows"]
        ports, loads = native_inputs(data["neighbors"], data["reverse"], raw)
    depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = [{peer: int(depth[i, slot]) for slot, peer in p} for i, p in enumerate(ports)]
    graph = nx.Graph((i, j) for i, p in enumerate(links) for j in p)
    if set(links[12]) != {16} or set(links[16]) != {0, 12} or len(links) != 80:
        raise ValueError("The selected owners no longer form the same pendant path")
    contacts = []
    for a, b in ((0, 16), (16, 12)):
        first, second = links[a][b], links[b][a]
        if first != second or not first:
            raise ValueError("Unmatched priority")
        contacts.append(dict(edge=[a, b], priority=first))
    contacts.sort(key=lambda x: x["priority"])
    return dict(
        release=RELEASE,
        seed=SEED,
        level=1,
        manifest_sha256=DIGEST,
        archive_sha256=ARCHIVE,
        enrolled=graph.number_of_edges(),
        central_gateways=[peer for _, peer in ports[0]],
        home_loads_12_16_0=[loads[i] for i in (12, 16, 0)],
        contacts=contacts,
    )
