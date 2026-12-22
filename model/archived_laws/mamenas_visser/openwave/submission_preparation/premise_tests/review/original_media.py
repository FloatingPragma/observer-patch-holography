"""Verify the supplementary source and screen readouts against the locally mounted original formation records."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
G = HERE.parents[2] / "gravity_geometry"


def read(path):
    return json.loads(path.read_bytes())


def main(base):
    manifest = read(base / "manifest.json")
    marker = read(G / "row19_overlap/full_credit/formation-marker.json")
    manifest_id = sha256((base / "manifest.json").read_bytes()).hexdigest()
    assert manifest_id == marker["archive_manifest_sha256"]
    result = {"archive_manifest_sha256": manifest_id, "source_19": {}, "stars_28": {}}
    for row in marker["readings"]:
        name = row["source_file"]
        path = base / name
        digest = sha256(path.read_bytes()).hexdigest()
        assert digest == row["sha256"] == manifest["files"][name]["sha256"]
        local = np.array(row["all_sites_sector_first_matches_last_matches"])
        with np.load(path, allow_pickle=False) as original:
            word = original["words"].astype(np.int64)
            sectors = ((word[:, None] >> np.arange(12)) & 1).ravel()
            assert np.array_equal(local[:, 0], sectors)
            if "haar" in name:
                vector = original["source_amplitudes"].reshape(-1, 2, 3)[
                    np.arange(len(sectors)), sectors
                ]
                vector = vector / np.linalg.norm(vector, axis=1)[:, None]
                h = np.abs(np.sum(vector**2, axis=1)) ** 2
            else:
                # All first Cartesian vectors are explicitly stipulated by the uniform initialization.
                h = np.ones(len(sectors))
            assert (
                abs(np.mean(h) - row["audited_h_mean"]) < 1e-8
                and abs(np.var(h) - row["audited_h_spatial_variance"]) < 1e-8
            )
        first, last = (4 * local[:, j] / marker["bank"] - 1 for j in (1, 2))
        addressed = np.corrcoef(first, last)[0, 1]
        perm = np.arange(len(sectors))
        for i in range(12):
            for s in (0, 1):
                selected = np.flatnonzero(
                    (sectors == s) & (np.arange(len(sectors)) % 12 == i)
                )
                perm[selected] = np.roll(selected, 1)
        shuffled = np.corrcoef(first, last[perm])[0, 1]
        assert abs(addressed - row["matched_sites"]["addressed"]["correlation"]) < 1e-8
        assert abs(shuffled - row["matched_sites"]["permuted"]["correlation"]) < 1e-8
        result["source_19"][name] = dict(
            archive_sha256=digest,
            original_marker_mean=h.mean(),
            original_marker_variance=h.var(),
            coaddressed_correlation=addressed,
            permuted_correlation=shuffled,
            sites=len(sectors),
        )
    # Each parent contributes four consecutive triangles. Read all preselected
    # blocks by seek, checking the original reciprocal endpoints of each spoke.
    with np.load(G / "row28_level/full_credit/contacts.npz") as reference:
        for L in (12, 13):
            target = reference[f"L{L}_stars"]
            width = (5 * 4**L) // 80
            source_bytes = 0
            cuts = []
            with ExitStack() as opened:
                f = {
                    k: opened.enter_context((base / f"L{L}.{k}").open("rb"))
                    for k in ["internal", "gates", "external", "external2"]
                }
                for b in range(80):
                    key = f"MV-OW28-horizon-stars/{L}/{b}".encode()
                    start = (
                        b * width
                        + (int(sha256(key).hexdigest(), 16) % (width // 128)) * 128
                    )
                    raw = {}
                    for k, stream in f.items():
                        shape = 9 if k == "internal" else 3
                        stream.seek(start * 4 * shape)
                        contents = stream.read(128 * 4 * shape)
                        source_bytes += len(contents)
                        raw[k] = (
                            np.frombuffer(contents, dtype=np.uint8)
                            .reshape(128, 4, shape)
                            .astype(np.int32)
                        )
                    heads = raw["internal"][:, :, 0] + 256 * raw["internal"][:, :, 1]
                    cut = 0
                    for j in range(128):
                        mismatches = []
                        for slot in range(3):
                            sibling = (slot + 1) % 3
                            ends = [heads[j, 3], heads[j, sibling]]
                            for name in ["gates", "external", "external2"]:
                                one, two = (
                                    raw[name][j, 3, slot],
                                    raw[name][j, sibling, 1],
                                )
                                ends.extend(
                                    [one, two]
                                    if name == "gates"
                                    else [one & 15, two & 15]
                                )
                            assert np.array_equal(target[128 * b + j, slot], ends)
                            x, y, q, r, a, h, c, d = ends
                            assert (q % 16) * 16 + q // 16 == r and a == h and c == d
                            mismatches.append(
                                bool(((x >> (q % 16)) ^ (y >> (q // 16))) & 1)
                            )
                        cut += int(all(mismatches))
                    cuts.append(cut)
            result["stars_28"][L] = {
                "strata": len(cuts),
                "central_children": len(cuts) * 128,
                "isolated": sum(cuts),
                "original_bytes_read": source_bytes,
                "all_exported_fields_verified": True,
            }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("formation_archive", type=Path)
    main(cli.parse_args().formation_archive)
