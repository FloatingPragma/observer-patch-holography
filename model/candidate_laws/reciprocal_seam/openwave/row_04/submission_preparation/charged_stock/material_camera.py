"""Check the material cohort from its native station and reciprocal port records."""

import argparse
import gzip
from hashlib import file_digest
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RADIUS = 64


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ball(center, neighbors):
    owners = frontier = {center}
    for _ in range(RADIUS):
        frontier = {peer for site in frontier for peer in neighbors(site)} - owners
        owners = owners | frontier
    return owners


def extract(source, receipt_file):
    import numpy as np

    receipt = json.loads(receipt_file.read_bytes())
    reference = json.loads((HERE / "data/core-meter.json").read_bytes())
    require(receipt["release"] == reference["release"], "Wrong material release")
    for name, digest in reference["inputs_sha256"].items():
        with (source / name).open("rb") as stream:
            require(file_digest(stream, "sha256").hexdigest() == digest, f"Wrong source for {name}")
    count = receipt["buffered_owners"]
    keys = np.memmap(source / "keys.u64", dtype="<u8", mode="r", shape=(count,))
    graph = np.memmap(source / "neighbors.u32", dtype="<u4", mode="r", shape=(count, 3))
    reverse = np.memmap(source / "reverse.u8", dtype="u1", mode="r", shape=(count, 3))
    rows = np.memmap(source / "rows.u8", dtype="u1", mode="r", shape=(count, 48))
    core = np.memmap(source / "core-mask.u8", dtype="u1", mode="r", shape=(count,))
    offset = int(reference["center"]) - int(receipt["key_offset_base"])
    center = int(np.searchsorted(keys, offset))
    require(int(keys[center]) == offset, "Camera center absent")

    owners = ball(center, lambda site: graph[site])
    halo = {peer for site in owners for peer in graph[site]} - owners
    stations = []
    for site in sorted(owners | halo):
        ports = [[int(graph[site, slot]), int(reverse[site, slot]),
                  int.from_bytes(rows[site, 8 + 2*slot:10 + 2*slot].tobytes(), "little"),
                  int(rows[site, 4 + slot])] for slot in range(3)]
        stations.append([int(site), int(keys[site]), int(core[site]), int(rows[site, 0]),
                         int(rows[site, 1]), ports])
    return {"center_index": center, "key_offset_base": receipt["key_offset_base"], "stations": stations}


def assess(data):
    reference = json.loads((HERE / "data/core-meter.json").read_bytes())
    stations = {index: (offset, core, initial, final, ports)
                for index, offset, core, initial, final, ports in data["stations"]}
    require(len(stations) == len(data["stations"]), "Duplicate station")
    center = data["center_index"]
    require(stations[center][0] + int(data["key_offset_base"]) == int(reference["center"]),
            "Wrong observer address")
    owners = ball(center, lambda site: [record[0] for record in stations[site][4]])
    selected = owners | {port[0] for site in owners for port in stations[site][4]}
    require(selected == stations.keys(), "Incomplete or excessive camera halo")
    births = {}
    for site in sorted(owners):
        _, core, load, final, ports = stations[site]
        require(core and len(ports) == 3, "Missing enrolled owner or port")
        history = []
        for slot, (peer, back, depth, packed) in enumerate(ports):
            kind, own, other = packed >> 4, packed & 3, (packed >> 2) & 3
            opposite = (kind << 4) | (own << 2) | other
            require(stations[peer][1] and stations[peer][4][back] == [site, slot, depth, opposite],
                    "Owners disagree on a reciprocal contact")
            require(depth != 65535, "Contact outside the archived camera")
            if depth:
                history.append((depth, peer, own, other, kind))
        for depth, peer, own, other, kind in sorted(history):
            require(own == load and kind == int({own, other} == {0, 2}), "Contradictory repair history")
            if kind:
                require(site not in births, "Repeated stock formation")
                births[site] = (peer, depth, sum(record[0] > depth for record in history))
                load = 1
        require(load == final, "Wrong terminal load")
    later_contacts = []
    for site, (peer, depth, later) in births.items():
        if peer in owners and site < peer:
            require(births[peer][:2] == (site, depth), "Birth histories differ")
            later_contacts.append(min(later, births[peer][2]))
    result = {"measured_sites": len(owners), "internal_formation_count": len(later_contacts),
              "followed_formed_pairs": sum(n >= 1 for n in later_contacts),
              "four_followups_formed_pairs": sum(n == 2 for n in later_contacts)}
    require(all(result[key] == reference[key] for key in result), "Different material cohort")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--camera", type=Path, default=HERE / "data/material-camera.json.gz")
    cli.add_argument("--extract", type=Path, metavar="MATERIAL")
    cli.add_argument("--receipt", type=Path, help="pinned Level 202 material source receipt")
    args = cli.parse_args()
    if args.extract is not None:
        if args.receipt is None:
            cli.error("--extract requires --receipt")
        data = extract(args.extract, args.receipt)
        result = assess(data)
        encoded = json.dumps(data, separators=(",", ":")).encode("ascii")
        args.camera.write_bytes(gzip.compress(encoded, mtime=0))
    else:
        result = assess(json.loads(gzip.decompress(args.camera.read_bytes())))
    print(json.dumps(result, indent=2))
