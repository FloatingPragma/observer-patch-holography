"""Room for the minimal charged and neutral cores on disjoint surveyed paths."""

import argparse
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from .minimal_cores import interval
from .free_fragments import ground, HERE, profile, require


def survey(archive):
    rings = profile.rings
    require(
        sha256((archive / "manifest.json").read_bytes()).hexdigest() == rings.MANIFEST, "Wrong archive"
    )
    m = archive / "material"
    keys = np.memmap(m / "keys.u64", mode="r", dtype="<u8")
    neighbours = np.memmap(m / "neighbors.u32", mode="r", dtype="<u4").reshape(-1, 3)
    rows = np.memmap(m / "rows.u8", mode="r", dtype="u1").reshape(-1, 48)
    core = np.memmap(m / "core-mask.u8", mode="r", dtype="u1")
    back = np.memmap(m / "reverse.u8", mode="r", dtype="u1").reshape(-1, 3)

    def tails(path, forbidden):
        if len(path) == 12:
            yield path
            return
        a = path[-1]
        i = int(keys.searchsorted(np.uint64(a)))
        choices = []
        for s, j0 in enumerate(neighbours[i]):
            j = int(j0)
            if j >= len(keys) or not core[j] or not (rows[i, 7] & (1 << s)):
                continue
            t = int(back[i, s])
            if t >= 3 or neighbours[j, t] != i or not (rows[j, 7] & (1 << t)):
                continue
            b = int(keys[j])
            if b not in path and b not in forbidden:
                choices.append(b)
        for b in sorted(choices):
            yield from tails([*path, b], forbidden)

    for t0 in (rings.TARGET, rings.TARGET[::-1]):
        for t in tails(t0, set(rings.REFERENCE)):
            for r0 in (rings.REFERENCE, rings.REFERENCE[::-1]):
                for r in tails(r0, set(t)):
                    edges = [*pairwise(t), *pairwise(r)]
                    gates = rings.enroll(archive, edges)[
                        "oriented_gates_owner_peer_slots_rank_receipts_flux"
                    ]
                    require(len(gates) == 22 and len(set(t + r)) == 24, "Incomplete comparison guide")
                    return {"target": t, "reference": r, "gates": gates}
    raise ValueError("No disjoint enrolled continuations")


def acquire(enrolled, export_trials=False):
    previous = json.loads((HERE / "minimal-cores.json").read_bytes())
    data = {}
    for name, weak in [("neutral", 2), ("charged", 1)]:
        cuts = {10: previous["sources"][f"{name}_10"]["free_fragments"]}
        whole = {}
        for width in (11, 12):
            whole[width] = ground(width, (2, 2, 2), weak, 0, 1, True, export_trials)
            cuts[width] = {}
            for sector, shape in [("singlets", (1, 1, 1)), ("octets", (2, 1))]:
                left = interval(width, shape, 1, 0)
                right = interval(width, shape, weak - 1, 0)
                cuts[width][sector] = [a + b for a, b in zip(left, right)]
        comparisons = []
        for width, source in whole.items():
            lo, hi = source["certified_energy_1e4"]
            for daughter, bounds in cuts.items():
                threshold = [min(b[j] for b in bounds.values()) for j in (0, 1)]
                comparisons.append(
                    {
                        "core": width,
                        "daughter": daughter,
                        "threshold_minus_core_1e4": [threshold[0] - hi, threshold[1] - lo],
                    }
                )
        data[name] = {"whole": whole, "fragments": cuts, "comparisons": comparisons}
    return {
        "manifest_sha256": profile.rings.MANIFEST,
        "release": previous["release"],
        "protocol_sha256": sha256((HERE / "WIDTH.md").read_bytes()).hexdigest(),
        "enrollment": enrolled,
        "sources": data,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--export-trials",
        action="store_true",
        help="Regenerate the two explicit twelve-site variational rays",
    )
    args = parser.parse_args()
    require(not args.export_trials or args.write, "Use --write with --export-trials")
    file = HERE / "wide-paths.json"
    if args.archive:
        paths = survey(args.archive)
    else:
        paths = json.loads(file.read_bytes())["enrollment"]
    result = acquire(paths, args.export_trials)
    if args.write:
        file.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(
            json.loads(json.dumps(result)) == json.loads(file.read_bytes()),
            "Wide-path comparison differs",
        )
    for name, row in result["sources"].items():
        print(name, row["comparisons"], flush=True)
