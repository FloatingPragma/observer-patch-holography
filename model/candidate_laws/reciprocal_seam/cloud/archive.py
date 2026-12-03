"""Stage v3 products and commit their checksum manifest after every object is verified."""
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path

import boto3
from botocore.exceptions import ClientError


BUCKET = "oph-lss202-484819296236-us-east-1"
ACCOUNT = "484819296236"


def archive(label, results, material):
    scope = "runs/20261201-versioned-v3/" + label
    if label == "level202":
        scope += "-r3000"
    client = boto3.client("s3", region_name="us-east-1")

    def upload(key, path):
        size = path.stat().st_size
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").digest()
            checksum = base64.b64encode(digest).decode()
            handle.seek(0)
            params = dict(Bucket=BUCKET, Key=f"{scope}/{key}", ExpectedBucketOwner=ACCOUNT)
            try:
                client.put_object(**params, Body=handle, ContentLength=size, ChecksumSHA256=checksum,
                                  IfNoneMatch="*", Metadata={"sha256": digest.hex()})
            except ClientError as error:
                if error.response["ResponseMetadata"]["HTTPStatusCode"] != 412:
                    raise
        remote = client.head_object(**params, ChecksumMode="ENABLED")
        if remote["ContentLength"] != size or remote.get("ChecksumSHA256") != checksum:
            raise ValueError(f"Stored bytes differ for {key}")
        return {"key": key, "bytes": size, "sha256": digest.hex()}

    receipt = json.loads((results / ("level13-observer0.json" if label == "level13" else "level202-central.json")).read_text())
    if label == "level13":
        prefix = json.loads((results / "all-observers-prefix.json").read_text())
        first, second = prefix["version_one"], prefix["version_two"]
        census = receipt["complete_graph_census"]
        if (not receipt["closure_certified"] or first["attempted"] != census["owners"]
                or first["new_origin_readings"] != 2*census["enrolled_seams"] or second["attempted"] != first["productive_updates"]):
            raise ValueError("Complete sphere prefix and census disagree")
    files = [upload(p.name, p) for p in sorted(results.iterdir()) if p.is_file() and p.name != "manifest.json"]
    names = ["geometry.json", "summary.json"]
    if label == "level202":
        names += ["boundary.json", "rows.u8", "neighbors.u32", "reverse.u8", "ports.u8", "keys.u64", "core-mask.u8"]
    else:
        names += ["base_provenance.json"]
    files += [upload("material/"+name, material/name) for name in names]
    manifest = {"release": "20261201-versioned-v3", "run": label, "files": files,
                "worker_bundle_sha256": os.environ["WORKER_SHA256"], "reporting_owners": receipt["reporting_owners"],
                "selected_origins": receipt["origin_count"], "last_exact_version": receipt["last_exact_version"],
                "closure_certified": receipt["closure_certified"]}
    path = results / "manifest.json"
    path.write_text(json.dumps(manifest, indent=2)+"\n")
    upload("manifest.json", path)
    print(f"Verified s3://{BUCKET}/{scope}/manifest.json", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", choices=["level13", "level202"])
    parser.add_argument("results", type=Path)
    parser.add_argument("material", type=Path)
    args = parser.parse_args()
    archive(args.label, args.results, args.material)
