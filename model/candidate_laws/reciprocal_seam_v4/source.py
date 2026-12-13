"""Verify both ends of the two live bridges against the deposited Level 1 wiring."""

from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..reciprocal_seam import RELEASE
from ..reciprocal_seam.engine import native_inputs

RUNS = Path(__file__).resolve().parents[1] / "reciprocal_seam/runs"
MANIFEST = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations/level1/manifest.json"
)
DIGEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
ARCHIVE = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
SEED = 2026120113


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_chart(mounted=False):
    runs = json.loads((RUNS / "manifest.json").read_bytes())
    row = next(r for r in runs["runs"] if r["level"] == 1 and r["seed"] == SEED)
    path = RUNS / row["archive"]
    if (
        runs["release"] != RELEASE
        or digest(path) != ARCHIVE
        or row["archive_sha256"] != ARCHIVE
    ):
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
    links = [
        {peer: int(depth[i, slot]) for slot, peer in p} for i, p in enumerate(ports)
    ]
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
