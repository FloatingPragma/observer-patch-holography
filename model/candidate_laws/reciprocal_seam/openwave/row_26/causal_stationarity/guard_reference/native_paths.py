"""Run the registered path census on independent native primary preparations."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from .....coupled.native import BOUNDARY_HASH, GEOMETRY, KERNEL_HASH, TABLE_HASH, calibrated_table, native_geometry
from .....coupled.geometry import pilot_geometry
from ....receipts import matches

HERE = Path(__file__).resolve().parent
KERNEL = HERE.parents[3] / "coupled"
OUT = HERE / "native-paths.json"
FIRST_SEED = 2031000000
SEEDS = 262144
ARMS = ("shared_guard", "births_first", "direct_guard")


def acquire(first=FIRST_SEED, trials=SEEDS):
    if (type(first) is not int or type(trials) is not int or first < 0 or trials <= 0
            or trials % 4 or trials >= 2**64 or first + trials > 2**64):
        raise ValueError("Expected four equal blocks within the unsigned 64-bit seed range")
    if sys.byteorder != "little":
        raise RuntimeError("The native release uses little-endian owner addresses")
    for name, digest in (("coupled_run.cpp", KERNEL_HASH), ("boundary_closure.hpp", BOUNDARY_HASH)):
        if sha256((KERNEL / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Different native source: {name}")
    graph = native_geometry(1, pilot_geometry())
    with TemporaryDirectory() as directory:
        root = Path(directory)
        calibrated_table(root)
        for name, array in zip(GEOMETRY, graph, strict=True):
            array.tofile(root / name)
        exe = root / "native-paths"
        subprocess.run(["c++", "-O3", "-std=c++17", "-I", KERNEL, HERE / "native_paths.cpp",
                        "-o", exe], check=True)
        output = subprocess.check_output([exe, root, str(first), str(trials)], text=True)
    records = [list(map(int, line.split())) for line in output.splitlines()]
    if len(records) != 12 or any(len(row) != 7 or min(row) < 0 for row in records):
        raise ValueError("Incomplete native seed census")
    blocks = [dict(zip(ARMS, records[k:k+3], strict=True)) for k in range(0, 12, 3)]
    totals = {arm: [sum(column) for column in zip(*(b[arm] for b in blocks), strict=True)]
              for arm in ARMS}
    if totals["direct_guard"][4:6] != [0, 0]:
        raise ValueError("A direct guard admitted opposite signed inner owners")
    return {"release_kernel_sha256": KERNEL_HASH, "boundary_header_sha256": BOUNDARY_HASH,
            "table_sha256": TABLE_HASH, "geometry_sha256": [sha256(a).hexdigest() for a in graph],
            "first_seed": first, "seeds": trials, "owners": len(graph[0]),
            "bins": ["neither", "first_only", "last_only", "00", "01", "10", "11"],
            "blocks": blocks, "totals": totals}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = acquire()
    if args.verify:
        if not matches(OUT, record):
            raise SystemExit("Different native primary receipts")
        print("Verified the unforced seed census and the held direct-guard constraint.")
    else:
        print(json.dumps(record, indent=2))
