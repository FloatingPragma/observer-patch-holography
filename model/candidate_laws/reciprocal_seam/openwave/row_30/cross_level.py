"""Audit tagged observer readouts through two journal comparisons on both spheres."""
import argparse
from contextlib import ExitStack
from fractions import Fraction
from functools import cache
from hashlib import file_digest
from itertools import combinations
import json
from pathlib import Path
import struct
from zipfile import ZipFile
import zlib

import numpy as np


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
SHARD_ROW = np.dtype([("key", ">u4"), ("peers", ">u4", 3),
                      ("ports", "u1", 6), ("material", "u1", 48)])


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_digest(path, digest):
    with path.open("rb") as f:
        require(file_digest(f, "sha256").hexdigest() == digest, f"Input digest differs: {path}")


def level13_material_records(shard_dir, manifest_path, identity_path):
    # This packed-shard reader consumes the published v2-to-v3 identity.
    # A caller may supply its own independently pinned historical runs directory.
    if identity_path.resolve() == (RUNS / "level13-material-identity.json").resolve():
        identity_path = RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"
    identity = json.loads(identity_path.read_text())
    require(identity["passed"] and identity["owners_compared_exhaustively"] == 20 * 4**13,
            "Level 13 material is not certified for v3")
    check_digest(manifest_path, identity["archived_manifest_sha256"])
    shards = json.loads(manifest_path.read_text())["shards"]
    first_keys = np.array([entry["first"] for entry in shards])
    used = {}

    @cache
    def open_shard(index):
        entry = shards[index]
        path = shard_dir / Path(entry["path"]).name
        check_digest(path, entry["sha256"])
        used[path.name] = entry["sha256"]
        raw = path.read_bytes()
        header = struct.Struct("<8sHHHII")
        magic, width, science, packed, frame, count = header.unpack_from(raw)
        require((magic, width, science, packed, frame, count) ==
                (b"JLAWFRM1", 4, 48, SHARD_ROW.itemsize, entry["frame_rows"], entry["count"]),
                "Bad level-13 archive framing")
        blocks = (count + frame - 1) // frame
        offsets = [struct.unpack_from("<I", raw, header.size + 8 * k + 4)[0]
                   for k in range(blocks)]
        offsets.append(struct.unpack_from("<I", raw, header.size+8*blocks)[0])
        require(offsets[-1] == len(raw), "Incomplete material shard")
        return raw, offsets

    @cache
    def records(index, frame):
        raw, offsets = open_shard(index)
        return np.frombuffer(zlib.decompress(raw[offsets[frame]:offsets[frame+1]]), dtype=SHARD_ROW)

    @cache
    def row(key):
        index = int(np.searchsorted(first_keys, key, side="right") - 1)
        entry = shards[index]
        block, offset = divmod(key - entry["first"], entry["frame_rows"])
        native = records(index, block)[offset]
        require(int(native["key"]) == key, "Wrong native address")
        return native

    return row, used


def level13_rows(shard_dir, manifest_path, identity_path):
    records, used = level13_material_records(shard_dir, manifest_path, identity_path)

    @cache
    def row(key):
        record = records(key)
        return tuple(map(int, record["peers"])), record["material"]

    return row, used


def level202_rows(folder, receipt):
    n = receipt["buffered_owners"]
    dims = {"keys.u64": ("<u8", (n,)), "rows.u8": ("u1", (n, 48)),
            "neighbors.u32": ("<u4", (n, 3)), "core-mask.u8": ("u1", (n,))}
    arrays = {}
    for name, (dtype, shape) in dims.items():
        path = folder / name
        check_digest(path, receipt["inputs_sha256"][name])
        arrays[name] = np.memmap(path, dtype=dtype, shape=shape, mode="r")
    keys = arrays["keys.u64"]

    @cache
    def row(key):
        i = int(np.searchsorted(keys, key))
        require(i < n and int(keys[i]) == key and arrays["core-mask.u8"][i] == 1,
                "Observer outside certified core")
        peers = arrays["neighbors.u32"][i]
        require(all(p < n for p in peers), "Exterior stub")
        return tuple(map(int, keys[peers])), arrays["rows.u8"][i]

    return row


def enrolled_graph(reader):
    @cache
    def neighbors(owner):
        peers, material = reader(owner)
        require(material[47] == 1, "Not a complete material reading")
        enrolled = {}
        for slot, peer in enumerate(peers):
            opposite_peers, opposite = reader(peer)
            back = opposite_peers.index(owner)
            own_vote = (int(material[7]) >> slot) & 1
            other_vote = (int(opposite[7]) >> back) & 1
            if own_vote and other_vote:
                enrolled[slot] = peer
        return enrolled

    return neighbors


def central_reads(path, receipt, max_version=2):
    """Stream the original NPZ journal in bounded memory, including the billion-origin run."""
    check_digest(path, receipt["journal_file_sha256"])
    result = {}
    previous_key = previous_version = 0
    size = receipt["origin_count"]
    with ZipFile(path) as archive, ExitStack() as stack:
        streams = []
        for name in ("offset_delta", "version_delta", "port_and_load"):
            source = stack.enter_context(archive.open(name + ".npy"))
            require(np.lib.format.read_magic(source) == (1, 0), "Unexpected NPY version")
            shape, _, dtype = np.lib.format.read_array_header_1_0(source)
            require(shape == (size,), "Journal length differs")
            streams.append((source, dtype))
        for first in range(0, size, 1 << 20):
            count = min(1 << 20, size-first)
            deltas, ranks, readings = [
                np.frombuffer(stream.read(count*dtype.itemsize), dtype=dtype, count=count)
                for stream, dtype in streams]
            keys = previous_key + np.cumsum(deltas, dtype=np.int64)
            versions = previous_version + np.cumsum(ranks, dtype=np.int64)
            for i in np.flatnonzero(versions <= max_version):
                slot, load = divmod(int(readings[i]), 4)
                result[int(keys[i])] = (int(versions[i]), slot, load)
            previous_key, previous_version = int(keys[-1]), int(versions[-1])
    return result


def roundtrip_reads(reader, neighbors, center):
    """Replay two literal rounds of exchanging tagged facts with native enrolled peers."""
    sources = {center, *neighbors(center).values()}
    tables = {}
    for owner in sources:
        tables[owner] = {owner: (0, 3, int(reader(owner)[1][0]))}
        for slot, peer in neighbors(owner).items():
            tables[owner][peer] = (1, slot, int(reader(peer)[1][0]))
    result = dict(tables[center])
    for slot, peer in neighbors(center).items():
        for tag, (_, _, load) in tables[peer].items():
            if tag not in result:
                result[tag] = (2, slot, load)
    return result


def equation(rows):
    """Find an integer rank contradiction, independently of the force/mass sign choice."""
    for i, j in combinations(range(len(rows)), 2):
        x, y, z = rows[i]["equation"]
        u, v, w = rows[j]["equation"]
        determinant = x*v-u*y
        if not determinant:
            continue
        a = Fraction(z*v-w*y, determinant)
        b = Fraction(x*w-u*z, determinant)
        misses = [r["site_key_offset"] for r in rows if a*r["equation"][0]+b*r["equation"][1]!=r["equation"][2]]
        return {"a": str(a), "b": str(b), "fit": [rows[i]["site_key_offset"],rows[j]["site_key_offset"]],
                "rejected_rows":misses}
    raise ValueError("Singular fitting rows")


def measured_test(reader, center, published):
    adjacent = enrolled_graph(reader)
    observed = roundtrip_reads(reader, adjacent, center)
    require(observed == published, "Literal copy rounds differ from the actual receiver journal")
    sites = sorted(published, key=lambda owner: (published[owner][0], owner))
    stencil = {owner: adjacent(owner) for owner in sites}
    # Reconstruct what EACH neighbouring receiver reads about the CENTRAL origin,
    # rather than using the neighbouring origins delivered to a single observer.
    presence = {}
    shell = {center, *adjacent(center).values()}
    for owner in sites:
        local = roundtrip_reads(reader, adjacent, owner)
        observed_version, _, central_load = local[center]
        require(observed_version == published[owner][0] and central_load == int(reader(center)[1][0]),
                "Transposed receiving timeline disagrees with reciprocal tag propagation")
        presence[owner] = observed_version

    assays = {}
    for field in ("retained", "newly_arrived", "wave_control"):
        rows = []
        for i in sites:
            peers = stencil[i].values()
            if len(peers) != 3:
                continue
            d = presence[i]
            if field == "wave_control":
                # A deliberate nonzero initial field at t=1 exercises both signs of the Laplacian.
                v0, v1 = 0, int(i in shell)
                lap = sum(int(peer in shell) - v1 for peer in peers)
                v2 = 2*v1 - v0 + Fraction(lap, 4) - Fraction(v1, 8)
            else:
                predicate = (lambda t: d <= t) if field == "retained" else (lambda t: d == t)
                v0, v1, v2 = map(int, (predicate(t) for t in range(3)))
                def neighbour_value(peer):
                    if field == "retained":
                        return int(peer in shell)
                    return int(peer in shell and peer != center)
                lap = sum(neighbour_value(peer) - v1 for peer in peers)
            rows.append({"site_key_offset":i, "equation":[lap,-v1,v2-2*v1+v0]})
        fit = equation(rows)
        witness = [{**r, "equation":list(map(str,r["equation"]))} for r in rows]
        assays[field] = {**fit,"rows":witness}
    require(assays["wave_control"]["rejected_rows"] == []
            and (assays["wave_control"]["a"], assays["wave_control"]["b"]) == ("1/4","1/8"),
            "Positive control failed")
    return {"center_key_offset":center,"actual_central_readings_through_2":len(observed),
            "source_load":int(reader(center)[1][0]),"central_material_clock_booked":bool(reader(center)[1][22]==1),
            "native_slot_and_load_verified":True, "receiver_tag_versions":presence,
            "enrolled_gateway_neighbors_by_native_slot":stencil,"fits":assays}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--level13-shards", type=Path, required=True)
    cli.add_argument("--level13-manifest", type=Path, required=True)
    cli.add_argument("--level13-journal", type=Path, required=True)
    cli.add_argument("--level202-material", type=Path, required=True)
    cli.add_argument("--runs", type=Path, default=RUNS)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    r13 = json.loads((args.runs/"level13-observer0.json").read_text())
    r202path = args.runs/"level202-r3000/level202-central.json"
    r202 = json.loads(r202path.read_text())
    small, shard_hashes = level13_rows(args.level13_shards,args.level13_manifest,
                                       args.runs/"level13-material-identity.json")
    large = level202_rows(args.level202_material, r202)
    out = {}
    for receipt, reader, journal in ((r13,small,args.level13_journal),
                                     (r202,large,r202path.parent/r202["journal"])):
        center = int(receipt["observer_native_address"])-int(receipt["key_offset_base"])
        result = measured_test(reader, center, central_reads(journal, receipt))
        out[str(receipt["level"])] = {**result, "journal_sha256":receipt["journal_file_sha256"],
                                     "receiver_native_address":receipt["observer_native_address"],
                                     "sphere_complete":bool(receipt["closure_certified"])}
    out["level13_shards_sha256"] = shard_hashes
    result = json.dumps(out, indent=2)+"\n"
    if args.verify:
        require(json.loads(result)==json.loads((HERE/"cross_level.json").read_text()), "Different replay")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
