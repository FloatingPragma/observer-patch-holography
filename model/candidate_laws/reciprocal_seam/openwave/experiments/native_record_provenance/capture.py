"""Read two nested native slices and the archived radius-3,000 field instrument."""

from collections import deque
from hashlib import file_digest
from itertools import islice
import json
from pathlib import Path

import numpy as np

from ....cloud.reader_index import FIELDS
from ....cloud.verify_slice_graph import ARRAYS
from .... import face_history

MANIFESTS = {
    3000: "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    7904: "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
FIELD = "7bbcf703f38dd5a5d26556cb51a6966464fdfc934407ff25dc902d7dd3281bca"
LAST_TICK = 12
LAST_VERSION = 64
MOUNT = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


class Window:
    def __init__(self, archive, radius, rehash):
        name = f"level202-r{radius}"
        run = archive / name
        assert digest(run / "manifest.json") == MANIFESTS[radius]
        manifest = json.loads((run / "manifest.json").read_bytes())
        files = manifest["files"]
        assert (
            manifest["seed"] == 2026120202
            and manifest["release"] == "20261203-electric-seams-v1"
        )

        def verify(path, full=True):
            rel = str(path.relative_to(archive))
            assert path.stat().st_size == files[rel]["bytes"]
            if full or rehash:
                assert digest(path) == files[rel]["sha256"]

        self.material = run / "material"
        verify(self.material / "geometry.json")
        self.geometry = json.loads((self.material / "geometry.json").read_bytes())
        n = self.geometry["owners"]
        self.arrays = {}
        for key in (
            "keys.u64",
            "rows.u8",
            "electric.i8",
            "neighbors.u32",
            "reverse.u8",
            "core-mask.u8",
        ):
            dtype, width = ARRAYS[key]
            path = self.material / key
            verify(path, False)
            shape = (n,) if width == 1 else (n, width)
            self.arrays[key] = np.memmap(path, mode="r", dtype=dtype, shape=shape)
        idx = archive / "api" / name
        verify(idx / "versions.json")
        index = json.loads((idx / "versions.json").read_bytes())
        assert (
            index["seal_version"] is None and index["first_halo_version"] == radius + 1
        )
        assert int(index["observer"]) == int(self.geometry["center"])
        assert index["original_archive_sha256"] == files[manifest["journal"]]["sha256"]
        verify(idx / "version-entries.bin", False)
        spans = index["offsets"]
        data = np.fromfile(idx / "version-entries.bin", FIELDS, spans[LAST_VERSION + 1])
        self.arrivals = {}
        for version in range(LAST_VERSION + 1):
            for key, kind in data[spans[version] : spans[version + 1]]:
                k = int(key)
                assert k not in self.arrivals
                self.arrivals[k] = (version, *divmod(int(kind), 4))

    def row(self, key):
        keys = self.arrays["keys.u64"]
        i = int(np.searchsorted(keys, np.uint64(key)))
        assert int(keys[i]) == key and self.arrays["core-mask.u8"][i] == 1
        return i

    def origin(self, key):
        """Journal arrival + original material register, never the terminal-cohort bits."""
        i = self.row(key)
        version, ingress, reported = self.arrivals[key]
        row = self.arrays["rows.u8"][i]
        return [version, key, ingress, reported, *map(int, row[:3])]

    def seam(self, a, b):
        keys = self.arrays["keys.u64"]
        graph, reverse = self.arrays["neighbors.u32"], self.arrays["reverse.u8"]
        mat, electric = self.arrays["rows.u8"], self.arrays["electric.i8"]
        i, j = self.row(a), self.row(b)
        s = int(np.flatnonzero(graph[i] == j).item())
        t = int(reverse[i, s])
        assert graph[j, t] == i and reverse[j, t] == s and keys[i] == a and keys[j] == b
        assert (int(mat[i, 7]) >> s) & (int(mat[j, 7]) >> t) & 1
        return [
            a,
            b,
            s,
            t,
            int(mat[i, 4 + s]),
            int(mat[j, 4 + t]),
            int(electric[i, s]),
            int(electric[j, t]),
        ]

    def chart(self):
        """Hash ordered native ports, consent and primary flux throughout the ten-hop ball."""
        from hashlib import sha256

        keys, graph, reverse = (
            self.arrays[k] for k in ("keys.u64", "neighbors.u32", "reverse.u8")
        )
        rows, electric = self.arrays["rows.u8"], self.arrays["electric.i8"]
        root = self.row(face_history.HOME)
        queue = deque([(root, 0)])
        seen = {root}
        entries = []
        while queue:
            i, depth = queue.popleft()
            assert self.arrays["core-mask.u8"][i] and rows[i, 47] == 1
            links = []
            for s, j in enumerate(graph[i]):
                j = int(j)
                assert j < len(keys)
                t = int(reverse[i, s])
                assert graph[j, t] == i and reverse[j, t] == s
                links.append(
                    [int(keys[j]), t, int(rows[i, 4 + s]), int(electric[i, s])]
                )
                if depth < face_history.RADIUS and j not in seen:
                    queue.append((j, depth + 1))
                    seen.add(j)
            entries.append([int(keys[i]), int(rows[i, 7]), links])
        raw = json.dumps(sorted(entries), separators=(",", ":")).encode()
        return {
            "core_owners": len(seen),
            "native_ports_consent_and_primary_sha256": sha256(raw).hexdigest(),
        }


def extract(archive, rehash=False):
    fdir = archive / "level202-r3000/face-field"
    assert digest(fdir / "manifest.json") == FIELD
    fm = json.loads((fdir / "manifest.json").read_bytes())
    assert digest(fdir / "ticks.ndjson") == fm["files"]["ticks.ndjson"]["sha256"]
    with (fdir / "ticks.ndjson").open() as f:
        values = [json.loads(line) for line in islice(f, LAST_TICK + 1)]
    field = []
    for t, entry in enumerate(values):
        field.append([int(v, 16) for v in entry["outward_numerators_hex"]])
        assert (
            entry["tick"] == t
            and [-int(v, 16) for v in entry["peer_numerators_hex"]] == field[-1]
        )
    # Derive every intact face and all enrolled seams independently of the declared face list.
    initial, faces, provenance = face_history.load_chart(
        archive / "level202-r3000/material"
    )
    assert sorted(initial.items()) == [
        ((int(a), int(b)), v)
        for a, b, v in fm["chart_edges_and_initial_outward_thirds"]
    ]
    assert faces == [list(map(int, face)) for face in fm["declared_faces_by_offset"]]
    assert str(provenance["key_offset_base"]) == fm["key_offset_base"]
    targets = set()
    shared = []
    for radius in MANIFESTS:
        w = Window(archive, radius, rehash)
        assert w.geometry["address_base"] == fm["key_offset_base"]
        prefix = [w.origin(k) for k, (v, _, _) in w.arrivals.items() if v <= 12]
        # The first changed origin selects the witnessed primary seam. Read its partner's own copy.
        first = next(row[1] for row in prefix if row[4] != row[5])
        i = w.row(first)
        slot = int(w.arrays["rows.u8"][i, 3])
        partner = int(w.arrays["keys.u64"][w.arrays["neighbors.u32"][i, slot]])
        source_seam = w.seam(first, partner)
        edges = []
        for a, b in sorted(initial):
            edge = w.seam(a, b)
            assert initial[a, b] == edge[6]
            if edge[4] >> 4 == 1:
                targets.update((a, b))
            edges.append(edge)
        receivers = [list(map(int, p)) for p in fm["receivers_by_offset"]]
        targets.update(owner for pair in receivers for owner in pair)
        shared.append(
            {
                "prefix": prefix,
                "first_changed_origin_seam": source_seam,
                "field_chart_digest": w.chart(),
                "field_edges": edges,
                "field_faces": faces,
                "field_receivers": receivers,
                "field_station_arrivals": [w.origin(k) for k in sorted(targets)],
            }
        )
    assert shared[0] == shared[1]
    return {
        "release": "20261203-electric-seams-v1",
        "level": 202,
        "seed": 2026120202,
        "slice_manifest_sha256": {str(k): v for k, v in MANIFESTS.items()},
        "address_base": fm["key_offset_base"],
        "field_manifest_sha256": FIELD,
        "r3000_signed_field_numerators": field,
        **shared[0],
    }
