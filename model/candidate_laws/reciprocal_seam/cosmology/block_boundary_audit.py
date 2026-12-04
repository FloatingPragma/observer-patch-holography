"""Independently check block-load RMS and closure from paired native seams."""

import argparse
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def require(test, context):
    if not test:
        raise ValueError(context)


def audit(archive, case, source):
    run = case["run"]
    path = archive / source["manifest"]
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == case["manifest_sha256"] == source["manifest_sha256"], run)
    manifest = json.loads(raw)
    require(manifest["run"] == run and manifest["release"] == "20261203-electric-seams-v1"
            and manifest["seed"] == case["seed"] == source["seed"], run)
    owners = manifest["owners"]
    folder = archive / run / "material"

    def mapped(name, dtype, shape):
        path = folder / name
        pin = manifest["files"][f"{run}/material/{name}"]
        require(path.stat().st_size == pin["bytes"] == int(np.prod(shape))*np.dtype(dtype).itemsize, path)
        if name == "rows.u8":
            require(pin["sha256"] == case["registered_material_rows_sha256"], path)
        return np.memmap(path, mode="r", dtype=dtype, shape=shape)

    rows = mapped("rows.u8", "u1", (owners, 48))
    graph = mapped("neighbors.u32", "<u4", (owners, 3))
    back = mapped("reverse.u8", "u1", (owners, 3))
    keys = None if manifest["closure_certified"] else mapped("keys.u64", "<u8", (owners,))
    core = None if keys is None else mapped("core-mask.u8", "u1", (owners,))
    width = case["stations_per_panel"]
    offsets = case["panel_first_native_offsets"]
    require(all(a+width <= b for a, b in zip(offsets, offsets[1:])), run)
    finest = [[], []]
    direct = []
    sampled = sha256()
    cuts = {row["stations_per_subtriangle"]: 0 for row in case["paired_statistics"]}
    for offset in offsets:
        start = offset if keys is None else int(np.searchsorted(keys, offset))
        ids = np.arange(start, start+width, dtype=np.int64)
        native = ids if keys is None else keys[ids]
        require(np.array_equal(native, np.arange(offset, offset+width)) and offset % width == 0, (run, offset))
        require(core is None or np.all(core[ids] == 1), (run, offset, "nonreporting"))
        block = rows[ids]
        loads = block[:, :2]
        sampled.update(native.astype("<u8").tobytes())
        sampled.update(loads.tobytes())
        before, after = loads.T.astype(np.int64)
        w = block[:, 4:7]
        strict = (w >> 4) == 1
        delta = np.where(strict, 1-(w & 3).astype(int), 0)
        peers, reciprocal = graph[ids], back[ids]
        require(np.all(peers < owners) and np.all(reciprocal < 3)
                and np.all(graph[peers, reciprocal] == ids[:, None])
                and np.all(back[peers, reciprocal] == np.arange(3)), (run, offset, "facing slots"))
        peer_record = rows[peers, 4 + reciprocal]
        require(np.array_equal(strict, (peer_record >> 4) == 1)
                and np.all((np.abs(delta) == 1) == strict)
                and np.all(delta + np.where(strict, 1-(peer_record & 3).astype(int), 0) == 0)
                and np.all(after-before == delta.sum(axis=1)), (run, offset, "local transfer"))
        for rung, measured in enumerate(case["paired_statistics"]):
            size = measured["stations_per_subtriangle"]
            require(size == 4**rung and width % size == 0, (run, rung))
            first = start + ((ids-start)//size)*size
            outside = (peers < first[:, None]) | (peers >= first[:, None] + size)
            crossings = outside.sum(axis=1).reshape(-1, size).sum(axis=1)
            signed_net = np.where(outside, delta, 0).sum(axis=1).reshape(-1, size).sum(axis=1)
            require(np.all(crossings == 3*2**rung)
                    and np.all(crossings == measured["native_boundary_transfer_bound"])
                    and np.array_equal(signed_net, (after-before).reshape(-1, size).sum(axis=1)),
                    (run, offset, rung, "boundary identity"))
            cuts[size] += len(crossings)
        direct.append(int((outside & strict).sum()))
        finest[0].append(before)
        finest[1].append(after)
    require(sampled.hexdigest() == case["sampled_addresses_and_loads_sha256"], (run, "sample checksum"))
    before, after = [np.concatenate(sections) for sections in finest]
    for measured in case["paired_statistics"]:
        size = measured["stations_per_subtriangle"]
        first = np.arange(0, len(before), size)
        q0 = np.add.reduceat(before, first)-size
        q1 = np.add.reduceat(after, first)-size
        delta = q1-q0
        require(len(delta) == measured["subtriangles"] == cuts[size], (run, size, "subtriangle count"))
        for vector, key in ((q0, "initial_RMS_about_load_one"), (q1, "settled_RMS_about_load_one"),
                            (delta, "RMS_mean_load_change_in_paired_regions")):
            reading = sqrt(int(vector @ vector)/len(vector))/size
            require(isclose(reading, measured[key], rel_tol=1e-14), (run, size, key))
        require(int(np.max(np.abs(delta))) == measured["largest_absolute_net_load_change"],
                (run, size, "net transfer maximum"))
    require(len(before) == case["total_stations_read_at_both_cuts"], (run, "row count"))
    return {"run": run, "checked_subtriangles_by_size": cuts, "top_size": width,
            "top_panel_strict_crossings_range": [min(direct), max(direct)]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    stored = json.loads((HERE / "block-fluctuations.json").read_text())
    provenance = json.loads((HERE / "provenance.json").read_text())["runs"]
    for case in stored["runs"]:
        print(json.dumps(audit(args.archive, case, provenance[case["run"]]), allow_nan=False), flush=True)
