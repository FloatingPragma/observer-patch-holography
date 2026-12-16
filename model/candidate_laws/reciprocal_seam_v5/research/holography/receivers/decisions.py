"""Recover the selected v5 placements by the next public load comparison."""

import argparse
import json
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path
from struct import iter_unpack, pack

import numpy as np

from .stream import HERE, PIN, ROOT, SLICE, digest, read_verified


def project(material, stage):
    manifest = read_verified("manifest.json", PIN, ROOT)
    counts = json.loads((HERE / "loads.json").read_text())
    assert digest(stage / "index.i32") == counts["inputs"]["index"]
    indexes = np.memmap(stage / "index.i32", dtype="<i4", mode="r")
    n = counts["origins"]
    i = j = 0
    raw = sha256()
    reduced = sha256()
    with (
        (material / "rows.u8").open("rb") as src,
        (stage / "offers.bin").open("xb") as out,
    ):
        while a := src.read(48 * (1 << 20)):
            raw.update(a)
            arr = np.frombuffer(a, "u1").reshape(-1, 48)
            keys = indexes[i : i + len(arr)]
            take = keys >= 0
            m = int(take.sum())
            assert np.array_equal(keys[take], np.arange(j, j + m))
            # Keep load pairs, the ordering fields and a separate terminal control.
            b = np.empty((m, 10), "u1")
            b[:, :3] = arr[take, 4:7] & 15
            b[:, 3:9] = arr[take, 8:14]
            b[:, 9] = arr[take, 1]
            out.write(b.tobytes())
            reduced.update(b)
            i += len(arr)
            j += m
            if i % (1 << 25) == 0:
                print(i, j, flush=True)
    assert raw.hexdigest() == manifest["files"][SLICE + "/material/rows.u8"]["sha256"]
    assert i == manifest["owners"] and j == n
    result = {"raw_sha256": raw.hexdigest(), "offers_sha256": reduced.hexdigest()}
    (stage / "offers.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def draws(seed, shot):
    return b"reciprocal-seam-v5-odd\0" + pack("<2Q", seed, shot)


def verify_stars(path, prefix):
    """The odd low-end bit is hidden from the detector and used only as a control."""
    counts = [0, 0]
    wrong = invalid = peers = 0
    sample = []
    h = sha256()
    with path.open("rb") as src:
        while buf := src.read(1 << 22):
            h.update(buf)
            for w, p, q, other, after, center, terminal in iter_unpack("<3I4B", buf):
                assert p != q and bool(center) == (w == q)
                exchanged = after == (1 if center else other)
                before = other if center else 1
                assert after in (1, other) and exchanged == (before != after)
                counts[exchanged] += 1
                peers += 1 - center
                if terminal != after:
                    if terminal in (1, other):
                        wrong += 1
                    else:
                        invalid += 1
                draw = sha256(prefix + pack("<2Q", *sorted((p, q)))).digest()[0] & 1
                expected = (other + 1) // 2 + (draw ^ (p > q))
                assert (expected != 1) == exchanged
                if len(sample) < 3:
                    sample.append(
                        {
                            "center": w,
                            "peer": p,
                            "partner": q,
                            "next_reader": w if center else p,
                            "before": before,
                            "next_load": after,
                            "terminal": terminal,
                            "exchange": exchanged,
                        }
                    )
    return {
        "record_sha256": h.hexdigest(),
        "stay": counts[0],
        "exchange": counts[1],
        "read_peer": peers,
        "read_center": sum(counts) - peers,
        "wrong": wrong,
        "impossible": invalid,
        "examples": sample,
    }


def verify_internal(path, prefix):
    h = sha256()
    counts = [0, 0, 0]
    with path.open("rb") as src:
        while buf := src.read(10 << 19):
            h.update(buf)
            for a, b, n, bit in iter_unpack("<IIBB", buf):
                assert a < b and n < 3
                assert sha256(prefix + pack("<QQ", a, b)).digest()[0] & 1 == bit
                counts[n] += 1
    return {"predictions_sha256": h.hexdigest(), "matches_by_successors": counts}


def replay(stage, rows, info):
    from .loads import compute

    manifest = read_verified("manifest.json", PIN, ROOT)
    assert (
        info["raw_sha256"] == manifest["files"][SLICE + "/material/rows.u8"]["sha256"]
    )
    assert digest(stage / "offers.bin") == info["offers_sha256"]
    source = json.loads((HERE / "loads.json").read_text())
    prefix = draws(manifest["seed"], manifest["shot"])
    with tempfile.TemporaryDirectory() as tmp:
        decisions = Path(tmp) / "decisions"
        assert compute(rows, stage, decisions) == source
        stars = verify_stars(decisions, prefix)
        assert stars["stay"] + stars["exchange"] == source["counts"]["selected"]
        print(stars, flush=True)
        exe = Path(tmp) / "placements"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / "placements.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        report = json.loads(
            subprocess.check_output(
                [
                    str(exe),
                    str(rows),
                    str(stage),
                    str(source["origins"]),
                    str(manifest["owners"]),
                    str(decisions),
                ],
                text=True,
            )
        )
        print(report, flush=True)
        receipt = verify_internal(decisions, prefix)
        assert receipt["matches_by_successors"] == list(
            map(sum, report["by_successors"])
        )
        assert (
            report["internal"]
            == report["strict"]
            + report["equal"]
            + sum(receipt["matches_by_successors"])
            == 201848905
        )
        assert report["exits"] == 39506
    return {
        "manifest_sha256": PIN,
        "seed": manifest["seed"],
        "shot": manifest["shot"],
        "inputs": info,
        "stars": stars,
        "internal": {**report, **receipt},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("rows", type=Path)
    p.add_argument("stage", type=Path)
    p.add_argument("material", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "decisions.json")
    a = p.parse_args()
    info = project(a.material, a.stage)
    result = replay(a.stage, a.rows, info)
    a.out.write_text(json.dumps(result, indent=2) + "\n")
