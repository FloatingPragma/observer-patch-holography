"""Find actual later vacancy encounters at both ends of a strict v3 formation."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....v3.thermal_probes.work.work_probe import observed
from ...row_30.cross_level import RUNS, check_digest, level202_rows, require


HERE = Path(__file__).resolve().parent
WIDE = RUNS / "level202-r3000/level202-central.json"
WIDE_PIN = "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac"


def census(owners, reader):
    history = observed(reader)
    found = []
    births = 0
    for a in sorted(owners):
        for depth, b, qa, qb, strict in history(a)[2]:
            if not strict or b <= a or b not in owners:
                continue
            births += 1
            taps = []
            for source in (a, b):
                vacant = [(d, peer) for d, peer, own, other, kind in history(source)[2]
                          if d > depth and (own, other, kind) == (1, 0, 0) and peer in owners]
                if vacant:
                    d, peer = min(vacant)
                    taps.append({"rank": d, "source": source, "receiver": peer})
            if len(taps) == 2 and taps[0]["receiver"] != taps[1]["receiver"]:
                found.append({"birth": [a, b], "loads": [qa, qb], "rank": depth,
                              "taps": sorted(taps, key=lambda t: (t["rank"], t["source"]))})
    return {"stations": len(owners), "enclosed_formations": births, "eligible": found}


def small_spheres():
    panels = []
    for spec in json.loads((RUNS / "manifest.json").read_text())["runs"]:
        archive = RUNS / spec["archive"]
        check_digest(archive, spec["archive_sha256"])
        with np.load(archive, allow_pickle=False) as arrays:
            rows, graph = arrays["primary_rows"], arrays["neighbors"]
            def reader(site):
                return tuple(map(int, graph[site])), rows[site]
            panel = census(range(len(rows)), reader)
        panels.append({"level": spec["level"], "seed": spec["seed"],
                       "archive_sha256": spec["archive_sha256"], **panel})
    return panels


def central_ball(material):
    require(sha256(WIDE.read_bytes()).hexdigest() == WIDE_PIN, "Level 202 manifest changed")
    spec = json.loads(WIDE.read_text())
    by_offset = level202_rows(material, spec)
    def reader(site):
        return by_offset(np.uint64(site))
    center = int(spec["observer_native_address"]) - int(spec["key_offset_base"])
    sites = {center}
    frontier = sites.copy()
    for _ in range(64):
        frontier = {peer for owner in frontier for peer in reader(owner)[0]} - sites
        sites.update(frontier)
    return {"level": 202, "seed": spec["base_seed"], "receipt_sha256": WIDE_PIN,
            "address_offset_base": spec["key_offset_base"], "center_offset": center,
            "radius": 64, **census(sites, reader)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--level202", type=Path, help="Verify the radius-64 central region instead")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = central_ball(args.level202) if args.level202 else small_spheres()
    if args.verify:
        filename = "core-contacts.json" if args.level202 else "small-contacts.json"
        require(result == json.loads((HERE / filename).read_text()), "Contacts differ from receipt")
        print(f"Verified {filename}")
    else:
        print(json.dumps(result, indent=2))
