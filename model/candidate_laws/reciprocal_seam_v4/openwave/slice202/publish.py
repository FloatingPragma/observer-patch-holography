"""Publish only enumerated scientific observations. Verify remote bytes before each manifest."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import boto3
from botocore.config import Config

from ....reciprocal_seam.cloud import electric_publish as public
from ....reciprocal_seam.cloud import electric_storage as storage

HERE = Path(__file__).resolve().parent
CAMPAIGN = "20261213-v4-r13952-01"
SPHERES = "20261213-v4-spheres-01"
ROOT = f"local-replays/joined-law/{CAMPAIGN}/observations/"
SLICE = "level202-r13952"
SLICE_PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
PRIMARY = {"neighbors.u32", "ports.u8", "reverse.u8", "rows.u8", "electric.i8"}


def promote(client, run, publish):
    is_slice = run == SLICE
    job = CAMPAIGN if is_slice else SPHERES
    public.SOURCE_ROOT = f"runs/{job}/results/"
    public.DEST_ROOT = ROOT
    marker = run + "/manifest.json"
    rec, tag = public.authenticated_json(
        client, marker, SLICE_PIN if is_slice else None
    )
    assert rec["job"] == job and rec["release"] == public.RELEASE
    files = rec["files"]
    if is_slice:
        assert rec["last_exact_version"] == 13952 and not rec["closure_certified"]
        names = {
            "execution.json",
            "geometry-certificate.json",
            "registration.json",
            "level202-central.json",
            "level202-central-route.txt.gz",
            "level202-central-journal.npz",
        }
        material = PRIMARY | {
            "keys.u64",
            "geometry.json",
            "core-mask.u8",
            "summary.json",
            "boundary.json",
            "electric-summary.json",
        }
        key = run + "/registration.json"
        _, spec = public.authenticated_json(client, key, files[key]["sha256"])
        assert spec["bytes"] == files[key]["bytes"]
        files[key] = spec
    else:
        level = int(run[5:])
        ref = json.loads((HERE / "spheres_reference.json").read_bytes())[str(level)]
        b = ref["base"]
        assert rec["reference_manifest_sha256"] == ref["manifest_sha256"]
        assert rec["owners"] == b["owners"] and rec["level"] == level
        assert rec["raw_origin_rows_sha256"] == ref["central"]["raw_origin_rows_sha256"]
        assert rec["seal_version"] == ref["central"]["seal_version"]
        assert (
            rec["journal"]["complete_graph_census"]
            == ref["central"]["complete_graph_census"]
        )
        assert rec["journal"]["last_exact_version"] + 1 == rec["seal_version"]
        names = {f"{run}-observer0-journal.npz", "route.txt.gz"}
        material = PRIMARY
        for item, pin in {
            **b["geometry_sha256"],
            "rows.u8": b["rows_sha256"],
            "electric.i8": b["electric_sha256"],
        }.items():
            assert files[f"{run}/material/{item}"]["sha256"] == pin
    assert set(files) == {run + "/" + f for f in names} | {
        run + "/material/" + f for f in material
    }

    def one(item):
        key, spec = item
        public.promote(client, key, spec, audit_only=not publish)
        print("Verified", key, flush=True)

    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(one, files.items()))
    one((marker, tag))
    print(marker, tag["sha256"], sum(x["bytes"] for x in files.values()), flush=True)


def local(client, folder, publish):
    if folder.name == "journals":
        d = json.loads((HERE / "depth.json").read_bytes())
        assert d["manifest_sha256"] == SLICE_PIN
        pins = {"histories.json": d["histories_sha256"]}
        pins["exchanges.json"] = json.loads((folder / "histories.json").read_bytes())[
            "exchanges_sha256"
        ]
        for item in d["records"]:
            for suffix, key in [
                (".npz", "journal_sha256"),
                (".tsv.gz", "histogram_sha256"),
            ]:
                pins[str(item["receiver"]) + suffix] = item[key]
        marker = "histories.json"
        assert len(pins) == 16
    elif folder.name == "release":
        marker = "manifest.json"
        record = (HERE / "receipts/release.json").read_bytes()
        assert json.loads(record)["manifest_sha256"] == SLICE_PIN
        pins = json.loads(record)["files"]
        assert set(pins) == {"calibrate.json", "long_13952.json", "long_13952.npz"}
        pins[marker] = sha256(record).hexdigest()
    elif folder.name == "spheres":
        pins = {}
        for level in range(1, 5):
            name = f"level{level}-seed2026120113.npz"
            pins[name] = storage.fingerprint(
                HERE.parents[2] / "reciprocal_seam/runs" / name
            )[0]
        marker = "manifest.json"
        pins[marker] = storage.fingerprint(folder / marker)[0]
    else:
        assert folder.name == "reports"
        marker = "complete.json"
        completion = (HERE / "receipts/reports" / marker).read_bytes()
        report = json.loads(completion)
        assert report["manifest_sha256"] == SLICE_PIN and report["job"] == CAMPAIGN
        pins = report["reports"]
        assert set(pins) == {"follow.json", "arrival.json", "census.json"}
        pins[marker] = sha256(completion).hexdigest()

    def one(name):
        path = folder / name
        digest, checksum, _ = storage.fingerprint(path)
        assert digest == pins[name]
        key = ROOT + folder.name + "/" + name
        if publish:
            storage.upload(client, public.PUBLIC, key, path)
        spec = dict(
            sha256=digest, s3_checksum_sha256=checksum, bytes=path.stat().st_size
        )
        public.verify(key, public.head(client, public.params(public.PUBLIC, key)), spec)
        print("Verified", name, digest, flush=True)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(one, sorted(set(pins) - {marker})))
    one(marker)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--publish",
        action="store_true",
        help="Default checks public copies without writing",
    )
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--run", choices=[SLICE, "level8", "level10", "level13"])
    g.add_argument("--local", type=Path)
    a = p.parse_args()
    if not __debug__:
        p.error("Assertions required")
    client = boto3.client(
        "s3",
        region_name=storage.REGION,
        config=Config(
            max_pool_connections=48, retries={"max_attempts": 8, "mode": "standard"}
        ),
    )
    if a.run:
        promote(client, a.run, a.publish)
    else:
        local(client, a.local, a.publish)
