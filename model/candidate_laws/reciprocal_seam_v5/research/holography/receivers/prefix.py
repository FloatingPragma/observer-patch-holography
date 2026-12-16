"""Reconstruct complete certified prefixes before comparing any journal fields."""

import argparse
import json
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path

import numpy as np

from .stream import HERE, PANEL, PIN, ROOT, SLICE, digest, read_verified

FIELD = np.dtype([("key", "<u4"), ("inside", "u1"), ("load", "u1")])
FILES = ("keys.u64", "core-mask.u8", "visits.u8", "neighbors.u32", "electric.i8")


def project(material, stage):
    """Obtain only the public home load, the key for matching, and membership in the reporting core."""
    run = read_verified("manifest.json", PIN, ROOT)
    expected = {
        key: run["files"][SLICE + "/material/" + key]["sha256"] for key in FILES
    }
    n = run["owners"]
    hashes = [sha256() for _ in range(3)]
    outcome = sha256()
    panel = {}
    last = -1
    stock = np.array([0, 1, 1, 1, 1, 1, 2], np.uint8)
    with (
        (material / FILES[0]).open("rb") as names,
        (material / FILES[1]).open("rb") as core,
        (material / FILES[2]).open("rb") as visit,
        (stage / "prefix.bin").open("xb") as out,
    ):
        for start in range(0, n, 1 << 22):
            m = min(n - start, 1 << 22)
            inputs = (names.read(8 * m), core.read(m), visit.read(12 * m))
            for h, b in zip(hashes, inputs, strict=True):
                h.update(b)
            a = np.frombuffer(inputs[0], "<u8")
            assert (
                len(a) == m
                and last < int(a[0])
                and int(a[-1]) < 2**32
                and np.all(a[1:] > a[:-1])
            )
            last = int(a[-1])
            f = np.empty(m, FIELD)
            f["key"] = a
            f["inside"] = np.frombuffer(inputs[1], "u1")
            assert np.all(f["inside"] <= 1)
            source = np.frombuffer(inputs[2], "u1").reshape(m, 12)[:, 0]
            assert np.all(source[f["inside"] != 0] < 7)
            f["load"] = stock[np.where(f["inside"], source, 0)]
            for key in PANEL:
                if int(a[0]) <= key <= last:
                    pos = a.searchsorted(key)
                    assert int(a[pos]) == key and f["inside"][pos]
                    panel[key] = start + int(pos)
            outcome.update(f)
            out.write(f.tobytes())
        assert not (names.read(1) or core.read(1) or visit.read(1))
    for i, h in enumerate(hashes):
        assert h.hexdigest() == expected[FILES[i]]
    for key in FILES[3:]:
        assert digest(stage / key) == expected[key]
    assert set(panel) == set(PANEL)
    info = {
        "manifest_sha256": PIN,
        "material": expected,
        "size": n,
        "roots": [panel[key] for key in PANEL],
        "projection_sha256": outcome.hexdigest(),
    }
    (stage / "prefix.json").write_text(json.dumps(info, indent=2) + "\n")
    return info


def consume(f, size):
    h = sha256()
    while size:
        data = f.read(min(size, 1 << 22))
        if not data:
            raise ValueError("Incomplete prediction")
        h.update(data)
        size -= len(data)
    return h.hexdigest()


def forecast(stage, meta):
    labels = (
        "receiver",
        "origins",
        "last",
        "cut",
        "outside_c",
        "need_more_than_c",
        "max_radius",
        "route_radius",
    )
    output = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "prefix"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / "prefix.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with subprocess.Popen(
            [str(exe), str(stage), str(meta["size"]), *map(str, meta["roots"])],
            stdout=subprocess.PIPE,
        ) as process:
            f = process.stdout
            for key in PANEL:
                data = f.read(32)
                if len(data) != 32:
                    raise ValueError("Missing prefix summary")
                row = dict(
                    zip(labels, np.frombuffer(data, "<u4").tolist(), strict=True)
                )
                assert row["receiver"] == key
                row["raw_origin_rows_sha256"] = consume(f, 14 * row["origins"])
                print(row, flush=True)
                output.append(row)
            subsets = np.frombuffer(f.read(512), "<u4").tolist()
            assert sum(subsets) == meta["size"]
            common = consume(f, 4 * subsets[-1])
            assert not f.read(1)
        assert process.returncode == 0
    return {
        "panels": output,
        "total": sum(row["origins"] for row in output),
        "pattern": {str(i): n for i, n in enumerate(subsets) if n > 0},
        "common_keys_sha256": common,
    }


def compare(answer):
    # Only now unseal the seven comparison digests and the name list.
    manifest = read_verified("manifest.json", PIN, ROOT)
    key = "journals/histories.json"
    pin = manifest["files"][SLICE + "/" + key]["sha256"]
    record = read_verified(key, pin, ROOT)
    measured = {row["receiver"]: row for row in record["records"]}
    for row in answer["panels"]:
        observed = measured[row["receiver"]]
        assert (
            row["origins"] == observed["origins"]
            and row["last"] == observed["productive_ticks"]
        )
        assert row["raw_origin_rows_sha256"] == observed["raw_origin_rows_sha256"]
    return pin


def subset(rows):
    from .assess import HASH
    from .stream import ROW

    assert digest(rows) == HASH
    data = np.memmap(rows, mode="r", dtype=ROW)
    h = sha256()
    for a in range(0, len(data), 1 << 21):
        h.update(data["k"][a : a + (1 << 21)].copy())
    return h.hexdigest()


def replay(stage, material, rows):
    meta = project(material, stage)
    outcome = forecast(stage, meta)
    pin = compare(outcome)
    assert subset(rows) == outcome["common_keys_sha256"]
    return {**meta, **outcome, "histories_sha256": pin}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    p.add_argument("material", type=Path)
    p.add_argument("rows", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "prefix.json")
    a = p.parse_args()
    result = replay(a.stage, a.material, a.rows)
    a.out.write_text(json.dumps(result, indent=2) + "\n")
