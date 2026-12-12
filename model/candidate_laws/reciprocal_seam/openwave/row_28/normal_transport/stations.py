"""Bounded extraction of the 14 identified stations on the three surveyed rings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUNS = RS / "runs"
CUT = RUNS / "level202-r7904"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
SURVEY = HERE.parent / "central_capacity/readings.json"
HOME = 1597151118


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def survey():
    path = CUT / "manifest.json"
    assert digest(path) == MANIFEST
    record = json.loads(path.read_bytes())
    chart = json.loads(SURVEY.read_bytes())
    assert chart["manifests_sha256"][CUT.name] == MANIFEST
    assert record["release"] == chart["release"] == "20261203-electric-seams-v1"
    return record, chart["faces"]


def extract(folder):
    run, faces = survey()
    n = run["owners"]

    def array(path, dtype, columns):
        file = folder / path
        assert (
            file.stat().st_size == run["files"][f"{CUT.name}/material/{path}"]["bytes"]
        )
        return np.memmap(file, mode="r", dtype=dtype, shape=(n, columns))

    keys = array("keys.u64", "<u8", 1).ravel()
    ports = array("ports.u8", "u1", 3)
    graph = array("neighbors.u32", "<u4", 3)
    rows = array("rows.u8", "u1", 48)
    core = array("core-mask.u8", "u1", 1).ravel()
    centres = sorted({u for ring in faces for u in ring})
    out = []
    for u in centres:
        i = int(keys.searchsorted(u))
        assert keys[i] == u and core[i] == 1
        out.append(
            dict(
                owner=u,
                index=i,
                ports=ports[i].tolist(),
                neighbors=keys[graph[i]].tolist(),
                row=bytes(rows[i]).hex(),
            )
        )
    return out


def check(folder=None):
    data = json.loads((HERE / "stations.json").read_bytes())
    if folder:
        assert data == extract(folder)
    run, faces = survey()
    station = {r["owner"]: r for r in data}
    assert len(station) == len(data) == 14 and len(faces) == 3
    geom = CUT / "material/geometry.json"
    assert digest(geom) == run["files"][f"{CUT.name}/material/geometry.json"]["sha256"]
    assert json.loads(geom.read_bytes())["center_index"] == station[HOME]["index"]
    for ring in faces:
        assert len(set(ring)) == len(ring) == 6
        for i, u in enumerate(ring):
            record = station[u]
            row = bytes.fromhex(record["row"])
            assert len(row) == 48 and row[47] == 1
            arrival = record["neighbors"].index(ring[i - 1])
            exit_port = record["neighbors"].index(ring[(i + 1) % 6])
            assert exit_port == (1 + arrival) % 3
            assert all(row[7] & (1 << j) for j in [arrival, exit_port])
    return station, faces


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--extract", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    if args.extract:
        print(json.dumps(extract(args.folder), indent=1))
    else:
        check(args.folder)
        print("Matched 14 local records on the mounted aperture.")
