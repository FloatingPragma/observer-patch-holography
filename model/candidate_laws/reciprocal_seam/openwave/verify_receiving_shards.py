"""Read the original radius-2582 and radius-3000 Level 202 material directories.

Run from RER with its NumPy environment. Pass each extracted material directory
as a positional argument. Use --check to compare every input digest and count
with receiving-shards.json. The input URLs and pinned manifest digests are
recorded there; both runs are at sharp electric shot zero of the same seed.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

RELEASE = "20261203-electric-seams-v1"
ARCHIVE = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/" + RELEASE + "/observations/"
MANIFEST = {
    2582: "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1",
    3000: "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
}
FILES = {"keys.u64": ("<u8", 1), "core-mask.u8": ("u1", 1),
         "rows.u8": ("u1", 48), "electric.i8": ("i1", 8)}
REFERENCES = {"neighbors.u32": ("<u4", 3), "reverse.u8": ("u1", 3)}
BLOCK = 131072


def require(test, message):
    if not np.all(test):
        raise ValueError(message)


def read_cut(folder, radius):
    sector = json.loads((folder / "geometry.json").read_bytes())
    summary = json.loads((folder / "electric-summary.json").read_bytes())
    require((sector["level"], sector["core_radius"], summary["release"]) == (202, radius, RELEASE),
            "Wrong preparation, source radius or law release")
    require(summary["schema"] == "oph.reciprocal-seam.electric.v1" and summary["record_bytes"] == 8,
            "Unexpected electric record schema")
    layout = FILES | (REFERENCES if radius == 3000 else {})
    owners = sector["owners"]
    arrays = {}
    for name, (dtype, width) in layout.items():
        field = np.memmap(folder / name, dtype=dtype, mode="r").reshape(owners, width)
        arrays[name] = field[:, 0] if width == 1 else field
    keys = arrays["keys.u64"]
    require(keys[1:] > keys[:-1], "Repeated or unsorted native address")
    hashes = {}
    for name in (*layout, "geometry.json", "electric-summary.json"):
        with (folder / name).open("rb") as stream:
            hashes[name] = file_digest(stream, "sha256").hexdigest()
    require(hashes["electric.i8"] == summary["electric_sha256"], "Electric digest mismatch")
    for name, expected in summary["input_sha256"].items():
        if name in hashes:
            require(hashes[name] == expected, "Electric source mismatch for " + name)
    run = "level202-r" + str(radius)
    receipt = {"run": run, "manifest": ARCHIVE + run + "/manifest.json",
               "manifest_sha256": MANIFEST[radius], "input_sha256": hashes,
               "owners": owners, "reporting": int(np.count_nonzero(arrays["core-mask.u8"])),
               "seed": summary["seed"], "shot": summary["shot"]}
    return int(sector["address_base"]), receipt, arrays


def audit(inner_folder, outer_folder):
    left_base, left, small = read_cut(inner_folder, 2582)
    right_base, right, large = read_cut(outer_folder, 3000)
    require(left_base == right_base and left["shot"] == right["shot"] == 0
            and left["seed"] == right["seed"] == 2026120202, "Unmatched seeds, shots or native addresses")
    keys = large["keys.u64"]
    overlap = np.zeros(len(keys), dtype=bool)
    counts = Counter()
    for start in range(0, left["owners"], BLOCK):
        cut = slice(start, start + BLOCK)
        old_keys = small["keys.u64"][cut]
        matches = np.searchsorted(keys, old_keys)
        require((matches < len(keys)).all() and np.array_equal(keys[matches], old_keys),
                "Earlier cut leaves the larger material chart")
        overlap[matches] = True  # Includes the entire smaller halo.
        core = small["core-mask.u8"][cut] == 1
        matched = matches[core]
        require(large["core-mask.u8"][matched] == 1, "An earlier core owner left the larger reporting core")
        for name in ("rows.u8", "electric.i8"):
            require(np.array_equal(large[name][matched], small[name][cut][core]), "Nested records differ: " + name)
        counts["identical_reporting_rows_in_overlap"] += len(matched)

    words, flux = large["rows.u8"], large["electric.i8"]
    graph, reverse, core = large["neighbors.u32"], large["reverse.u8"], large["core-mask.u8"]
    for slot in range(3):
        # 18 = strict flag 1, remote load 0, local load 2. Select the donor once.
        donors = np.flatnonzero((core == 1) & ~overlap & (words[:, 4 + slot] == 18))
        for start in range(0, len(donors), BLOCK):
            a = donors[start:start + BLOCK]
            b = graph[a, slot]
            require(b < len(keys), "A strict source has no recorded peer")
            keep = (core[b] == 1) & ~overlap[b]
            a, b = a[keep], b[keep]
            back = reverse[a, slot]
            require((back < 3).all() and (graph[b, back] == a).all(), "Strict peer does not point back")
            require((words[b, 4 + back] == 24) & (flux[a, slot] == -flux[b, back]), "Strict receipts disagree")
            require((words[a, 0] == 2) & (words[b, 0] == 0) & (words[a, 1] == 1) & (words[b, 1] == 1),
                    "Unexpected prepared or settled birth loads")
            donor_neutral = flux[a, 6] == 0
            require((donor_neutral & (flux[b, 6] == -3)) | ((flux[a, 6] == -3) & (flux[b, 6] == 0)),
                    "Unresolved sharp daughter charges")
            neutral = np.where(donor_neutral, a, b)
            rank = words[a, 8 + 2 * slot].astype(int) + 256 * words[a, 9 + 2 * slot].astype(int)
            require(rank == words[b, 8 + 2 * back].astype(int) + 256 * words[b, 9 + 2 * back].astype(int),
                    "Endpoints disagree on birth service order")
            subsequent = np.zeros(len(neutral), dtype=int)
            for port in range(3):
                word = words[neutral, 4 + port]
                next_rank = words[neutral, 8 + 2 * port].astype(int) + 256 * words[neutral, 9 + 2 * port].astype(int)
                later = ((word >> 4) != 3) & (next_rank > rank)
                require(((word[later] >> 4) == 0) & ((word[later] & 3) == 1) & (flux[neutral[later], port] == 0),
                        "A later primary service changed the neutral or transferred charge")
                subsequent += later
            counts.update(disjoint_core_births=len(a), neutral_at_donor=int(donor_neutral.sum()),
                          births_with_later_neutral_contact=int(np.count_nonzero(subsequent)),
                          later_quiet_load_one_zero_flux_receipts=int(subsequent.sum()))
    return {"release": RELEASE, "inputs": [left, right], "counts": dict(counts),
            "selection": "Both birth endpoints report in the outer core. Neither occurs in the inner core or halo.",
            "scope": "Disjoint spatial support within one preparation. Later primary contact order is recorded. Free-flight time, energy and spatial wave phase are unmeasured by these receipts."}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("inner_material", type=Path)
    parser.add_argument("outer_material", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = audit(args.inner_material, args.outer_material)
    if args.check:
        expected = json.loads(Path(__file__).with_name("receiving-shards.json").read_bytes())
        require(result == expected, "Input digests or observer counts differ from the preserved comparison")
    print(json.dumps(result, indent=2, allow_nan=False))
