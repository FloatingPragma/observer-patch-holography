"""Extract the portable observer records from an exposed confirmation export."""

import argparse
from array import array
from ast import literal_eval
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import sys
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
EXPOSED_BANK = "53007a0f2ebb72ff005e241d89dfdadf0a6875761b6ad3ed9df5a34c5626549d"


def file_hash(path):
    with path.open("rb") as stream:
        return sha256(stream.read()).hexdigest()


def npy_rows(archive, key, shape):
    with archive.open(key + ".npy") as stream:
        signature = stream.read(8)
        if signature != b"\x93NUMPY\x01\x00":
            raise ValueError("Unexpected count-array signature")
        header = literal_eval(
            stream.read(int.from_bytes(stream.read(2), "little")).decode("ascii")
        )
        if header != {"descr": "<i8", "fortran_order": False, "shape": shape}:
            raise ValueError("Unexpected count-array layout")
        data = array("q")
        data.frombytes(stream.read())
    if sys.byteorder != "little":
        data.byteswap()
    if len(data) != prod(shape):
        raise ValueError("Count-array length disagrees with its shape")
    return data


def four(data):
    return [list(data[i : i + 4]) for i in range(0, len(data), 4)]


def selected_positions(archive, rank, n, bank, parity):
    raw = npy_rows(archive, f"line_{rank}_{bank}", (2 * n, 16, 4))
    records = []
    for i in range(8 + parity, n - 8, 28):
        for column in (4, 11):
            sign_reads = []
            for offset in (0, -1, 1, -8, 8):
                first = ((2 * (i + offset)) * 16 + column) * 4
                sign_reads.append(list(raw[first : first + 4]))
            records.append([i, column, *sign_reads])
    return records


def extract(path):
    receipt_path = path / "result.json"
    provenance_path = path / "source_audit.json"
    full = json.loads(receipt_path.read_bytes())
    notices = json.loads(provenance_path.read_bytes())
    if not full["development"] or full["raw_count_sha256"] != EXPOSED_BANK:
        raise ValueError("This reader accepts the exact exposed export only")
    records = {
        "original_count_bank_sha256": EXPOSED_BANK,
        "inputs_sha256": {
            p.name: file_hash(p) for p in (receipt_path, provenance_path)
        },
        "arms": {},
    }
    for arm, row in full["arms"].items():
        if notices[arm]["refusals"] or row["refusals"]:
            raise ValueError(
                "The scoped development data has an unresolved selected tag"
            )
        n = row["dimers"]
        raw_path = path / f"{arm}.npz"
        records["inputs_sha256"][raw_path.name] = file_hash(raw_path)
        summary = {"scale": row["scale"], "dimers": n, "lines": []}
        with ZipFile(raw_path) as archive:
            for key, shape in (
                ("clock", (4, 2, 4)),
                ("coupling", (4, 4)),
                ("handoff", (2, 2, 2, 4)),
            ):
                summary[key] = four(npy_rows(archive, key, shape))
            # These are open and shuttered arrivals. The complementary counts
            # are read directly from the fixed denominators.
            summary["ruler_arrivals"] = list(
                npy_rows(archive, "ruler", (2 * n - 1, 2, 2))[1::2]
            )
            for s, line in row["lines"].items():
                rank = int(s)
                k = line["ordinary_macro_k"]
                if row["arm"] == "reference":
                    tag = row["all_scout_peak_tags"][rank - 1]
                    times = four(npy_rows(archive, f"line_{rank}_time", (2, 4)))
                    summary["lines"].append([rank, *k, tag, times])
                else:
                    summary["lines"].append([rank, *k, *line["macro_frequency"]])
            if arm == "native_2_180":
                ordered = [int(s) for s, line in row["lines"].items() if line["in_low"]]
                rank = ordered[len(ordered) // 2]
                tag = row["all_scout_peak_tags"][rank - 1]
                records["raw_example"] = {
                    "arm": arm,
                    "rank": rank,
                    "scout_tag": tag,
                    "time": four(npy_rows(archive, f"line_{rank}_time", (2, 4))),
                    "even": selected_positions(archive, rank, n, "even", 0),
                    "odd": selected_positions(archive, rank, n, "odd", 1),
                }
        records["arms"][arm] = summary
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "counts_and_intervals.json"
    data = (
        json.dumps(extract(args.export), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        with path.open("xb") as stream:
            stream.write(data)
    elif data != path.read_bytes():
        raise ValueError("Portable count excerpt differs from the archived export")
    print(f"Portable counts and intervals: {len(data):,} bytes")


if __name__ == "__main__":
    main()
