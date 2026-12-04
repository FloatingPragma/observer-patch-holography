"""Read native terminal clock records at and immediately around the source-work chart."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parents[5]
CAMERA = WORKSPACE / "large-defect-collider/docs/LSS/data/player-electric/face.json"
DEFAULT = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")


def require(test, message):
    if not test:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    contract = json.loads((HERE.parent/"row_19/cofacial-work.json").read_bytes())
    archive = args.archive / contract["run"]
    manifest_sha = sha256((archive/"manifest.json").read_bytes()).hexdigest()
    require(manifest_sha == contract["archiveManifestSha256"], "Different source run")
    raw = CAMERA.read_bytes()
    camera_sha = sha256(raw).hexdigest()
    require(camera_sha == contract["cameraSha256"], "Different camera")
    camera = {row[0]:row for row in json.loads(raw)["nodes"]}
    chart = frozenset(contract["ownersInOrder"])
    distance = dict.fromkeys(chart,0)
    for d in (1,2):
        rim = {peer for owner, steps in distance.items() if steps == d-1
               for peer in camera[owner][4] if peer is not None and peer not in distance}
        require(rim <= camera.keys(), "Camera clipped the chart")
        distance.update(dict.fromkeys(rim,d))
    result = []
    used = {}
    with (archive/"material/rows.u8").open("rb") as rows, (archive/"material/keys.u64").open("rb") as keys:
        def material(owner):
            idx = camera[owner][2]
            rows.seek(48*idx)
            keys.seek(8*idx)
            require(int.from_bytes(keys.read(8),"little") == owner, "Wrong native owner")
            row = rows.read(48)
            require(len(row) == 48 and row[47] == 1 and list(row[4:7]) == camera[owner][6],
                    "Missing native material record")
            used[owner] = row
            return row

        for owner in sorted(distance, key=lambda o: (distance[o],o)):
            row = material(owner)
            status, slot = row[22:24]
            exposure = list(struct.unpack_from("<HH",row,40))
            entry = {"owner":owner, "links_to_source_chart":distance[owner], "terminal_status":status,
                     "quadrature_byte":row[33], "exposures":exposure}
            if status == 1:
                require(slot < 3, "Bad native booking")
                peer = camera[owner][4][slot]
                back = camera[owner][5][slot]
                require(peer in camera and back < 3 and camera[peer][4][back] == owner, "Not a reciprocal booking")
                copy = material(peer)[37 + back]
                held_stock = row[2] == 1
                column = 31 if held_stock else 35
                expected = (8 if held_stock else 16) | ((row[column] & 1) << 1) | (row[column+1] & 1)
                require(copy == expected and row[33] != 255 and 65535 not in exposure,
                        "Native clock did not agree with its receiver")
                entry.update(booked_peer=peer, detector_copy=copy, touches_source_chart=peer in chart or owner in chart)
            else:
                require(row[33] == 255 and exposure == [65535,65535], "Unclassified terminal clock")
            result.append(entry)
    report = {
        "release":contract["release"], "run":contract["run"], "archive_manifest_sha256":manifest_sha,
        "camera_sha256":camera_sha,
        "tested_owner_counts_by_link_distance":dict(sorted(Counter(distance.values()).items())),
        "verified_bookings_by_link_distance":dict(sorted(Counter(r["links_to_source_chart"] for r in
                                                                  result if "booked_peer" in r).items())),
        "verified_native_bookings_touching_source_chart":sum(r.get("touches_source_chart",False) for r in result),
        "sampled_records_sha256":sha256(b"".join(struct.pack("<Q",o)+row for o,row in sorted(used.items()))).hexdigest(),
        "records":result,
    }
    output = json.dumps(report,indent=2)+"\n"
    if args.verify:
        require((HERE/"cofacial-clock-audit.json").read_text() == output, "Replay changed")
        print("Verified the native terminal clocks and their party receipts around the shared source chart.")
    else:
        print(output,end="")


if __name__ == "__main__":
    main()
