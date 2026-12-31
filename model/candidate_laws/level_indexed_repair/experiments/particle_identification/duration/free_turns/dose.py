"""Whole-sphere interactions of missing payments from the same source."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "vacancy.py"))


def collect():
    records = {}
    controls = json.loads(gzip.decompress((HERE / "vacancy.json.gz").read_bytes()))
    for level in (2, 3, 4):
        t = 2 * 4**level
        rows = {}
        for detour in (0, 1):
            for pattern in range(8):
                a, sites = LAB["opening"](level, 1477, detour, 0, 0)
                sites.append(29)
                missing = {h for k, h in enumerate((25, 15, t+19)) if pattern & (1 << k)}
                a.stock[12] = 4 - len(missing)
                doors = a.near[12].tolist()
                a.hand[12] = next(j for j in range(3)
                                  if set((doors+doors)[j:j+3-len(missing)]) == set(doors)-missing)
                data = LAB["capture"](a, sites, False, keep_endpoints=True)
                assert data == LAB["capture"](a, sites, True, keep_endpoints=True)
                if len(missing) < 2:
                    first = next(iter(missing), 0)
                    known = controls[str(level)]["rows"][f"1477/{detour}/{first}/0"]
                    assert data["sha256"] == known["sha256"]
                rows[f"{detour}/{pattern}"] = data
        chart = {str(h): [a.near[h].tolist(), a.priority[h].tolist()] for h in sites}
        records[str(level)] = dict(chart=chart, rows=rows)
        print(level, len(rows), flush=True)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "dose.json.gz"
    data = collect()
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(json.dumps(data, sort_keys=True).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())
