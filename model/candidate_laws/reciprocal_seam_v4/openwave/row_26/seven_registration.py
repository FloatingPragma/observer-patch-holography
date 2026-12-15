"""Check the seven contacts against the selected observer 0 prefix and reciprocal offers."""

from hashlib import sha256, file_digest
from pathlib import Path
import json
import sys
import numpy as np

OUT = Path(__file__).with_suffix(".json")
RUN = "level202-r3000"
RELEASE = "20261203-electric-seams-v1"
DIGEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
KEYS = [
    1549354427,
    1549354425,
    1549354378,
    1549354381,
    1549354383,
    1549354430,
    1549354373,
]
LABELS = "ABCDEFG"
PAIR = {3: 0, 1: 2, 10: 8, 0: 3, 2: 1, 8: 10}


def extract(base):
    manifest = (base / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == DIGEST
    data = json.loads(manifest)
    assert data["run"] == RUN and data["release"] == RELEASE
    assert data["seed"] == 2026120202 and data["last_exact_version"] == 3000
    checked = {}

    def require(name):
        path = base / name
        entry = data["files"][RUN + "/" + name]
        assert path.stat().st_size == entry["bytes"]
        with path.open("rb") as f:
            checked[name] = file_digest(f, "sha256").hexdigest()
        assert checked[name] == entry["sha256"]
        return path

    with np.load(require("level202-central-journal.npz"), allow_pickle=False) as z:
        ids = z["offset_delta"].cumsum()
        arrivals = z["version_delta"].cumsum(dtype=np.int32)
        readings = z["port_and_load"]
    assert np.all(ids[1:] > ids[:-1]) and ids[0] <= min(KEYS)
    assert len(ids) == data["origin_count"]
    assert np.array_equal(ids[arrivals == 0], [1597151118])
    n = data["owners"]

    def array(name, dtype, m=1):
        return np.memmap(
            require("material/" + name),
            mode="r",
            dtype=dtype,
            shape=(n, m) if m > 1 else (n,),
        )

    keys = array("keys.u64", "<u8")
    assert np.all(keys[1:] > keys[:-1])
    adj = array("neighbors.u32", "<u4", 3)
    back = array("reverse.u8", "u1", 3)
    ports = array("ports.u8", "u1", 3)
    core = array("core-mask.u8", "u1")
    rows = array("rows.u8", "u1", 48)

    def rank(i, e):
        return int(rows[i, 8 + 2 * e]) + 256 * int(rows[i, 9 + 2 * e])

    records = []
    for key in KEYS:
        i = np.searchsorted(keys, key)
        k = np.searchsorted(ids, key)
        assert keys[i] == ids[k] == key and rows[i, 47] == core[i] == 1
        assert readings[k] % 4 == rows[i, 0]
        slots = []
        for e in range(3):
            other = adj[i, e]
            f = back[i, e]
            assert adj[other, f] == i and back[other, f] == e
            slots.append(
                dict(
                    neighbour=int(keys[other]),
                    port=int(ports[i, e]),
                    opposite=int(ports[other, f]),
                    reply=int(f),
                    other_offers=int(rows[other, 7]),
                    rank=rank(i, e),
                    reverse=rank(other, f),
                )
            )
        records.append(
            dict(
                offset=key,
                receipt=int(arrivals[k]),
                home=int(rows[i, 0]),
                settled=int(rows[i, 1]),
                offers=int(rows[i, 7]),
                slots=slots,
            )
        )
    return dict(
        release=RELEASE,
        run=RUN,
        seed=data["seed"],
        manifest_sha256=DIGEST,
        files_sha256=checked,
        receiver=1597151118,
        records=records,
    )


def verify(data):
    assert (
        data["manifest_sha256"] == DIGEST
        and data["release"] == RELEASE
        and data["run"] == RUN
    )
    assert data["seed"] == 2026120202 and data["receiver"] == 1597151118
    records = data["records"]
    assert [r["offset"] for r in records] == KEYS
    assert [r["receipt"] for r in records] == [2098, 2097, 2096, 2095, 2096, 2098, 2094]
    assert [r["home"] for r in records] == [1, 1, 0, 2, 1, 1, 1]
    edges = {}
    for i, r in enumerate(records):
        assert r["settled"] == 1
        for e, s in enumerate(r["slots"]):
            assert PAIR[s["port"]] == s["opposite"]
            if not (r["offers"] >> e & s["other_offers"] >> s["reply"] & 1):
                continue
            assert s["rank"] == s["reverse"] > 0
            if s["neighbour"] not in KEYS:
                assert i == 6
                continue
            j = KEYS.index(s["neighbour"])
            t = records[j]["slots"][s["reply"]]
            assert (
                t["neighbour"] == KEYS[i]
                and t["port"] == s["opposite"]
                and t["reply"] == e
            )
            assert s["other_offers"] == records[j]["offers"]
            edges[LABELS[i] + LABELS[j]] = s["rank"]
    assert len(edges) == 12 and all(edges[e[::-1]] == p for e, p in edges.items())
    work = {}
    layers = []
    for edge in sorted((e for e in edges if e[0] < e[1]), key=edges.get):
        k = max(work.get(v, 0) for v in edge)
        if k == len(layers):
            layers.append([])
        layers[k].append(edge)
        for v in edge:
            work[v] = k + 1
    assert layers == [["BC"], ["CD", "BF"], ["DE", "AB"], ["DG"]]
    return layers


if __name__ == "__main__":
    info = extract(Path(sys.argv[1]))
    verify(info)
    OUT.write_text(json.dumps(info, indent=2) + "\n")
