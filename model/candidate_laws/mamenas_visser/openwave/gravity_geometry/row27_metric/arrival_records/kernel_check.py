"""Compare the observed endpoint-clock laws with the earlier native sequential sampler."""

import argparse
import ast
from bisect import bisect_right
import json
import math
from pathlib import Path
import struct
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def byte_bank(data):
    if data[:8] != b"\x93NUMPY\x01\x00":
        raise ValueError("Expected a version-one NumPy byte array")
    header_size = int.from_bytes(data[8:10], "little")
    header = ast.literal_eval(data[10 : 10 + header_size].decode("ascii").strip())
    body = data[10 + header_size :]
    if header["descr"] != "|u1" or header["shape"] != (len(body) // 2, 2):
        raise ValueError("Unexpected endpoint array")
    if header["fortran_order"]:
        n = len(body) // 2
        return list(zip(body[:n], body[n:]))
    return list(struct.iter_unpack("2B", body))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results = {}
    with (
        ZipFile(HERE.parent / "full_credit/native-times.npz") as previous,
        ZipFile(HERE / "records.zip") as new,
    ):
        for d in (0, 1):
            for c in (6, 8, 9):
                for r in (0, 1):
                    combined = []
                    for bank in (0, 1):
                        combined.extend(
                            byte_bank(previous.read(f"b{bank}_d{d}_c{c}_s{r}.npy"))
                        )
                    current = list(
                        struct.iter_unpack(
                            "<6H", new.read(f"fresh-d{d}-c{c}-b0-r{r}/times")
                        )
                    )
                    for old_idx, now_idx, field in (
                        (0, 5, "internal"),
                        (1, 2, "polar"),
                    ):
                        old = sorted(v[old_idx] for v in combined)
                        now = sorted(v[now_idx] for v in current)
                        n, m = len(old), len(now)
                        distance = max(
                            abs(bisect_right(old, t) / n - bisect_right(now, t) / m)
                            for t in range(98)
                        )
                        bound = sum(
                            math.sqrt(math.log(2 * 48 / 0.01) / (2 * z)) for z in (n, m)
                        )
                        if distance > bound:
                            raise ValueError(
                                f"Native timing samplers disagree for {(d, c, r, field)}"
                            )
                        results[f"d{d}-c{c}-r{r}-{field}"] = distance
    receipt = dict(
        old_per_arm=n,
        new_per_arm=m,
        fields=24,
        max_cdf_distance=max(results.values()),
        simultaneous_99_two_bank_bound=bound,
        distances=results,
    )
    path = HERE / "kernel.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2) + "\n")
    elif receipt != json.loads(path.read_bytes()):
        raise ValueError("Changed sequential-tape comparison")
    print(
        "24 original and revised endpoint CDFs",
        receipt["max_cdf_distance"],
        "simultaneous allowance",
        bound,
    )


if __name__ == "__main__":
    main()
