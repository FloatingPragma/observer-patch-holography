"""Publish the finished Level 13 observer dataset and check that its EC2 worker terminates."""
import argparse
import base64
import fcntl
import hashlib
import json
from pathlib import Path
import time
from urllib.request import urlopen

import boto3
from botocore.exceptions import ClientError


REGION = "us-east-1"
ACCOUNT = "484819296236"
RELEASE = "20261201-versioned-v3"
SOURCE = "oph-lss202-484819296236-us-east-1"
PUBLIC = "oph-model-sim-universe-20261123"
PREFIX = f"runs/{RELEASE}"
OUTPUT = f"local-replays/joined-law/{RELEASE}/observations/level13"
ASSETS = {
    "level13-observer0.json", "level13-observer0-journal.npz", "level13-observer0-route.txt.gz",
    "all-observers-prefix.json", "observer0-prefix.txt", "material/summary.json",
    "material/geometry.json", "material/base_provenance.json",
}


def run(instance, bundle, destination):
    s3 = boto3.client("s3", region_name=REGION)
    ec2 = boto3.client("ec2", region_name=REGION)
    source = f"{PREFIX}/level13"
    attempt = f"{PREFIX}/attempts/{bundle}"

    def read(key, optional=False):
        try:
            obj = s3.get_object(Bucket=SOURCE, Key=key, ExpectedBucketOwner=ACCOUNT)
        except ClientError as error:
            if optional and error.response["ResponseMetadata"]["HTTPStatusCode"] == 404:
                return None
            raise
        return obj["Body"].read()

    deadline = time.monotonic() + 4.5*3600
    last = None
    while time.monotonic() < deadline:
        progress = read(attempt+"/progress.json", optional=True)
        if progress:
            phase = json.loads(progress)["phase"]
            if phase != last:
                print(phase, flush=True)
                last = phase
        exit_record = read(attempt+"/exit.json", optional=True)
        if exit_record:
            exit_info = json.loads(exit_record)
            if exit_info["exit_code"] != 0:
                raise RuntimeError(f"Worker exited during {exit_info['phase']}")
            break
        time.sleep(30)
    else:
        raise TimeoutError("No successful exit within the bounded lifetime of the worker")
    raw_manifest = read(source+"/manifest.json")
    manifest = json.loads(raw_manifest)
    files = manifest["files"]
    if (manifest["worker_bundle_sha256"] != bundle or manifest["release"] != RELEASE
            or manifest["reporting_owners"] != 20*4**13 or not manifest["closure_certified"]
            or len(files) != len(ASSETS) or {f["key"] for f in files} != ASSETS):
        raise ValueError("Incomplete or unexpected finished dataset")

    def copy(key, sha, length):
        checksum = base64.b64encode(bytes.fromhex(sha)).decode()
        src = dict(Bucket=SOURCE, Key=source+"/"+key, ExpectedBucketOwner=ACCOUNT)
        dst = dict(Bucket=PUBLIC, Key=OUTPUT+"/"+key, ExpectedBucketOwner=ACCOUNT)
        head = s3.head_object(**src, ChecksumMode="ENABLED")
        if head["ContentLength"] != length or head["ChecksumSHA256"] != checksum:
            raise ValueError(f"Invalid staged asset {key}")
        # Conditional PUT preserves an existing public measurement. All selected
        # products fit in a single S3 object upload (< 5 GiB).
        downloaded = destination/(key.split("/")[-1]+".part")
        with downloaded.open("wb") as handle:
            s3.download_fileobj(SOURCE, src["Key"], handle, ExtraArgs={"ExpectedBucketOwner": ACCOUNT})
        with downloaded.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != sha:
                raise ValueError(f"Local audit failed for {key}")
            handle.seek(0)
            mime = "application/json" if key.endswith(".json") else "application/octet-stream"
            try:
                s3.put_object(**dst, Body=handle, ContentType=mime, ContentLength=length,
                              IfNoneMatch="*", ChecksumSHA256=checksum)
            except ClientError as error:
                if error.response["ResponseMetadata"]["HTTPStatusCode"] != 412:
                    raise
        verified = s3.head_object(**dst, ChecksumMode="ENABLED")
        if verified["ContentLength"] != length or verified["ChecksumSHA256"] != checksum:
            raise ValueError(f"Public result collision at {key}")
        if key in {"level13-observer0.json", "all-observers-prefix.json", "manifest.json"}:
            downloaded.replace(destination/key)
        else:
            downloaded.unlink()

    destination.mkdir(parents=True, exist_ok=True)
    for item in files:
        copy(item["key"], item["sha256"], item["bytes"])
    copy("manifest.json", hashlib.sha256(raw_manifest).hexdigest(), len(raw_manifest))
    url = "https://dovybzrnzxfo1.cloudfront.net/"+OUTPUT+"/manifest.json"
    with urlopen(url, timeout=45) as response:
        if response.read() != raw_manifest:
            raise ValueError("Anonymous archive manifest differs from the certified receipt")
    ec2.get_waiter("instance_terminated").wait(InstanceIds=[instance],
                                               WaiterConfig={"Delay": 15, "MaxAttempts": 40})
    (destination/"completion.json").write_text(json.dumps(
        {"manifest": url, "verified_public_files": len(files), "instance": instance,
         "terminal_state": "terminated", "exit": exit_info}, indent=2)+"\n")
    print("Published and verified", url, "and confirmed EC2 termination.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance")
    parser.add_argument("bundle")
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    with (args.destination / ".publisher.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args.instance, args.bundle, args.destination)
