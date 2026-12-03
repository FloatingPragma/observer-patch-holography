"""Publish only the v3 measured archive index files; verify every stored object."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import boto3
from botocore.exceptions import ClientError


BUCKET = "oph-model-sim-universe-20261123"
PREFIX = "local-replays/joined-law/20261201-versioned-v3/observations/api/"
RUNS = {"level1","level2","level3","level4","level8","level10","level15-patch","level202-r2582","level202-r3000"}
MEASURED_FILES = {"version-entries.bin","versions.json","first-receipts.u16","rows.u8","keys.u64",
                  "neighbors.u32","core-mask.u8","reporting-indices.u32","material-index.json"}


def send(s3, path, name, size, sha):
    if path.stat().st_size != size:
        raise ValueError(name)
    params = {"Bucket":BUCKET, "ExpectedBucketOwner":"484819296236", "Key":PREFIX+name}
    checksum = base64.b64encode(bytes.fromhex(sha)).decode()
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest() != sha:
            raise ValueError(name)
        f.seek(0)
        try:
            s3.put_object(**params,IfNoneMatch="*",Body=f,ContentLength=size,
                          ContentType="application/json" if name.endswith(".json") else "application/octet-stream",
                          CacheControl="public,max-age=31536000,immutable",ChecksumSHA256=checksum,Metadata={"sha256":sha})
        except ClientError as e:
            if e.response["ResponseMetadata"]["HTTPStatusCode"] != 412:
                raise
    saved = s3.head_object(**params,ChecksumMode="ENABLED")
    if saved.get("ChecksumSHA256") != checksum or saved["ContentLength"] != size:
        raise ValueError("Remote object mismatch for "+name)


def publish(root):
    index = json.loads((root/"index.json").read_text())
    s3 = boto3.client("s3",region_name="us-east-1")
    def item(entry):
        name,data = entry
        parts = name.split("/")
        if len(parts) != 2 or parts[0] not in RUNS or parts[1] not in MEASURED_FILES:
            raise ValueError("Outside measured query-index dataset: "+name)
        send(s3,root/name,name,data["bytes"],data["sha256"])
    with ThreadPoolExecutor(max_workers=5) as pool:
        list(pool.map(item,index["files"].items()))
    f = root/"index.json"
    send(s3,f,"index.json",f.stat().st_size,hashlib.sha256(f.read_bytes()).hexdigest())
    print(f"Verified {len(index['files'])} measurement index objects and the public manifest")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    publish(parser.parse_args().folder)
