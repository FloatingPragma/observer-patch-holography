"""Read held native-face and two-collector instruments on fresh level-202 slices."""

import argparse
import gzip
from hashlib import sha256, shake_256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.reference import BASE
from model.experiments.mamenas_visser_formation.sphere_slice import (
    form_slice,
    json_addresses,
    wide_word,
)
from ..native_face_census import measure as census
from ..two_collector_work import measure as collectors

HERE = Path(__file__).resolve().parent
LEVEL = 202
FACES = (1, 7, 13, 18)
WINDOW = 8192


def compare_contacts(result):
    by_cell = {record["cell"]: record for record in result["records"]}
    count = 0
    for record in by_cell.values():
        for slot, contact in enumerate(record["peers"]):
            other = contact["peer_cell"]
            if other <= record["cell"] or other not in by_cell:
                continue
            back = contact["peer_slot"]
            reply = by_cell[other]["peers"][back]
            assert reply == {
                "port": contact["peer_port"],
                "peer_port": contact["port"],
                "peer_cell": record["cell"],
                "peer_slot": slot,
            }
            for kind in ("external", "external2"):
                a = bytes.fromhex(record["cell_bytes_hex"][kind])[slot]
                b = bytes.fromhex(by_cell[other]["cell_bytes_hex"][kind])[back]
                assert (a ^ b) & 15 == 0
            count += 1
    return count


def run(protocol):
    cfg = json.loads(protocol)
    face_labs = [np.random.default_rng(seed) for seed in census.SEEDS]
    collector_labs = [np.random.default_rng(seed) for seed in collectors.SEEDS]
    calibration = [collectors.calibrate(lab)[:3] for lab in collector_labs]
    gaps = [[r["positive_gap_interval_99"] for r in cal[0]] for cal in calibration]
    minimum_work = min(2 * (clear[0] - marked[1]) for clear, marked in gaps)
    assert minimum_work > 0
    rows = []
    width = 4**LEVEL
    for face in FACES:
        key = b"OPH/Mamenas-Visser/level202-lepton-pilot/address/v1\0" + bytes([face])
        offset = int.from_bytes(shake_256(key).digest(51), "big") % (width - WINDOW + 1)
        start = face * width + offset
        marks = [
            (c, word.bit_length() - 1)
            for c in range(start, start + WINDOW)
            if (word := wide_word(BASE + LEVEL, c, 0) & 4095).bit_count() == 1
        ]
        row = {
            "root_face": face,
            "first_address": str(start),
            "singleton_count": len(marks),
        }
        rows.append(row)
        if not marks:
            row["refusal"] = "No singleton in the window"
            continue
        cell, port = marks[0]
        row.update(source=str(cell), port=port)
        try:
            patch = form_slice(cfg, LEVEL, cell, 1)
            single = form_slice(cfg, LEVEL, cell, 0)
        except ArithmeticError as exc:
            row["refusal"] = str(exc)
            continue
        donor = next(record for record in patch["records"] if record["cell"] == cell)
        assert donor == single["records"][0]
        assert (
            int.from_bytes(
                bytes.fromhex(donor["cell_bytes_hex"]["internal"])[:2], "little"
            )
            == 1 << port
        )
        links = compare_contacts(patch)
        assert links == 3
        face_record = census.inspect(donor, face_labs)
        ports = census.faces(port)[0]
        collectors.gauge_audit(ports)
        collector_records = [
            collectors.observe(lab, donor, port, ports) for lab in collector_labs
        ]
        row.update(
            patch=json_addresses(patch),
            reciprocal_gateways=links,
            single_owner_records_agree=True,
            native_face=face_record,
            collector_face=ports,
            collectors=collector_records,
        )

    admitted = [row for row in rows if "patch" in row]
    banks = [
        rung
        for row in admitted
        for station in row["collectors"]
        for rung in station.values()
    ]
    summary = {
        "windows": len(rows),
        "accepted": len(admitted),
        "refused": len(rows) - len(admitted),
        "source_sector_singletons": sum(row["singleton_count"] for row in rows),
        "native_face_resolved": sum(
            row["native_face"]["observed_lower_99"] > 0 for row in admitted
        ),
        "active_two_collector_events": sum(
            row["active"]["transferred_lower_and_two_positive"] for row in banks
        ),
        "idle_two_collector_events": sum(
            row["idle"]["transferred_lower_and_two_positive"] for row in banks
        ),
        "minimum_work_99_rad_per_tick": minimum_work,
    }
    return {
        "level": LEVEL,
        "formation_protocol_sha256": sha256(protocol).hexdigest(),
        "window_addresses": WINDOW,
        "summary": summary,
        "native_face_seeds": census.SEEDS,
        "native_face_starts": census.SHOTS,
        "collector_seeds": collectors.SEEDS,
        "collector_starts": collectors.SHOTS,
        "collector_calibration": calibration,
        "windows": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol.read_bytes())
    path = HERE / "records.json.gz"
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        with path.open("xb") as receipt:
            receipt.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Level-202 slice records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
