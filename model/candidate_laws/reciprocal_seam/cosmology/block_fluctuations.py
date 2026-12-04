"""Compare measured initial and settled load fluctuations on nested native subtriangles."""

import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .central import checked, digest, require

HERE = Path(__file__).resolve().parent
LEVELS = (1, 2, 3, 4, 8, 10, 13)
PANEL_DEPTH = 7
PANELS_PER_FACE = 2


def mix(words):
    words = (words ^ (words >> 30)) * np.uint64(0xbf58476d1ce4e5b9)
    words = (words ^ (words >> 27)) * np.uint64(0x94d049bb133111eb)
    return words ^ (words >> 31)


def initial_load(keys, seed):
    """Independent check of the acquisition kernel's address-keyed choice(1, 7)."""
    addresses = mix(keys + np.uint64(0x9e3779b97f4a7c15))
    word = mix(np.uint64(seed) ^ addresses ^ mix(np.array([0xd1b54a32d192ed04], dtype=np.uint64)))
    stream = 1
    bad = word < 2
    while np.any(bad):
        stream += 4096
        mixer = mix(np.array([0xd1b54a32d192ed03 + stream], dtype=np.uint64))
        word[bad] = mix(np.uint64(seed) ^ addresses[bad] ^ mixer)
        bad = word < 2
    basis = word % 7
    return 1 + (basis == 6).astype(np.uint8) - (basis == 0).astype(np.uint8)


def whole_panels(level):
    depth = min(level, PANEL_DEPTH)
    leaves = 4**depth
    per_face = 4**(level - depth)
    if per_face == 1:
        indices = np.arange(20)
    else:
        # Evenly placed in address order within each root face. No load was used to select panels.
        offsets = ((2 * np.arange(PANELS_PER_FACE) + 1) * per_face) // (2 * PANELS_PER_FACE)
        indices = (np.arange(20)[:, None] * per_face + offsets).ravel()
    return depth, (indices * leaves).tolist()


def slice_panels(keys, core, centre):
    # Examine a fixed address window centred on the receiving address. Keep only complete
    # blocks made up of reporting owners. Use evenly spaced candidates when more than 40 fit.
    leaves = 4**PANEL_DEPTH
    middle = int(keys[centre]) // leaves
    possible = np.arange(middle - 256, middle + 257, dtype=np.uint64) * leaves
    starts = np.searchsorted(keys, possible)
    stops = np.searchsorted(keys, possible + leaves)
    found = [int(start) for start, stop in zip(starts, stops, strict=True)
             if stop - start == leaves and np.all(core[start:stop])]
    require(len(found) >= 40, "Fewer than 40 complete reporting panels in the registered key window")
    picks = ((2 * np.arange(40) + 1) * len(found)) // 80
    return PANEL_DEPTH, [found[p] for p in picks]


def fluctuation_scale(prepared, settled, depth):
    result = []
    for rung in range(depth + 1):
        cells = 4**rung
        q0 = prepared.reshape(-1, cells).sum(axis=1, dtype=np.int64) - cells
        q1 = settled.reshape(-1, cells).sum(axis=1, dtype=np.int64) - cells
        change = q1 - q0
        require(np.max(abs(change)) <= 3 * (2**rung), "Material transfer exceeded its subtriangle cut")
        expected_rms = sqrt(2 / (7 * cells))
        sample_rms = np.sqrt(np.mean(q0**2)) / cells
        settled_rms = np.sqrt(np.mean(q1**2)) / cells
        result.append({
            "stations_per_subtriangle": cells,
            "subtriangles": len(q0),
            "initial_RMS_about_load_one": float(sample_rms),
            "settled_RMS_about_load_one": float(settled_rms),
            "independent_preparation_RMS_reference": expected_rms,
            "initial_to_reference_RMS_ratio": float(sample_rms / expected_rms),
            "settled_to_initial_RMS_ratio": float(settled_rms / sample_rms) if sample_rms else None,
            "RMS_mean_load_change_in_paired_regions": float(np.sqrt(np.mean(change**2)) / cells),
            "largest_absolute_net_load_change": int(np.max(abs(change))),
            "native_boundary_transfer_bound": 3 * (2**rung),
        })
    return result


def measure(archive, run, expected):
    manifest_path = archive / expected["manifest"]
    manifest = json.loads(manifest_path.read_text())
    require(digest(manifest_path) == expected["manifest_sha256"] and manifest["run"] == run
            and manifest["release"] == "20261203-electric-seams-v1", "Wrong material manifest")
    prefix = f"{run}/material/"
    geo = json.loads(checked(archive, manifest, prefix + "geometry.json").read_text())
    folder = archive / prefix
    owners = manifest["owners"]
    path = folder / "rows.u8"
    require(path.stat().st_size == manifest["files"][prefix + "rows.u8"]["bytes"] == 48 * owners,
            "Invalid primary material row count")
    rows = np.memmap(path, mode="r", dtype="u1", shape=(owners, 48))
    keys = None
    if manifest["closure_certified"]:
        level = geo["level"]
        require(owners == 20 * 4**level, "Wrong closed sphere inventory")
        depth, starts = whole_panels(level)
    else:
        keys = np.memmap(folder / "keys.u64", mode="r", dtype="<u8", shape=owners)
        core = np.memmap(folder / "core-mask.u8", mode="r", dtype="u1", shape=owners)
        depth, starts = slice_panels(keys, core, geo["center_index"])
    count = 4**depth
    panel_starts = []
    initial, final = [], []
    samples = sha256()
    independent_control = []
    for start in starts:
        load = np.array(rows[start:start + count, :2])
        ids = (np.arange(start, start + count, dtype="<u8") if keys is None
               else keys[start:start + count])
        require(np.all(load <= 2) and np.all(np.diff(ids) == 1) and int(ids[0]) % count == 0,
                "A complete loaded native subtriangle could not be identified")
        require(np.array_equal(load[:, 0], initial_load(ids, manifest["seed"])),
                "Acquired preparation differs from the native preparation law")
        samples.update(ids.astype("<u8", copy=False).tobytes())
        samples.update(load.tobytes())
        panel_starts.append(int(ids[0]))
        initial.append(load[:, 0])
        final.append(load[:, 1])
        # The complete set of four subtriangles of one panel must add to its parent.
        independent_control.append(sum(map(int, load[:, 0])))
    initial = np.array(initial)
    final = np.array(final)
    require(np.array_equal(initial.sum(axis=1), independent_control), "Scalar and array sums differ")
    return {
        "run": run, "manifest_sha256": expected["manifest_sha256"],
        "registered_material_rows_sha256": manifest["files"][prefix + "rows.u8"]["sha256"],
        "sampled_addresses_and_loads_sha256": samples.hexdigest(),
        "seed": manifest["seed"], "panel_first_native_offsets": panel_starts,
        "stations_per_panel": count, "total_stations_read_at_both_cuts": int(initial.size),
        "all_initial_loads_match_independent_address_control": True,
        "paired_statistics": fluctuation_scale(initial, final, depth),
    }


def compare(archive):
    provenance = json.loads((HERE / "provenance.json").read_text())
    cases = [f"level{n}" for n in LEVELS] + ["level202-r7904"]
    return {
        "release": provenance["release"],
        "fixed_observer_comparison": "Each sampled station's own initial and settled material readings "
                                     "on the registered preparation. Use the same subtriangle in both cuts.",
        "address_scale": "The panel level and 4-way grouping are native chart coordinates. "
                         "No proper length, mass or clock calibration is assigned.",
        "reference": "Independent centered load has variance 2/7. Averaging m independent reports gives RMS sqrt(2/(7m)). "
                     "The seeded generator and shared seeds do not give independent preparations across sphere sizes.",
        "runs": [measure(archive, run, provenance["runs"][run]) for run in cases],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "block-fluctuations.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.archive), indent=2, allow_nan=False) + "\n")
