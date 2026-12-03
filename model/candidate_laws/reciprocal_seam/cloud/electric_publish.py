"""Promote verified native AWS observations to their immutable Atlas origin."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import PurePosixPath
import re

import boto3
from botocore.config import Config

from .. import RELEASE
from .electric_storage import ACCOUNT, BUCKET, PART_BYTES, REGION, head


PUBLIC = "oph-model-sim-universe-20261123"
SOURCE_ROOT = f"runs/{RELEASE}/observations/"
DEST_ROOT = f"local-replays/joined-law/{RELEASE}/observations/"
TEN = set("level1 level2 level3 level4 level8 level10 level13 level15-patch level202-r2582 level202-r3000".split())


def params(bucket,key):
    return {"Bucket":bucket,"Key":key,"ExpectedBucketOwner":ACCOUNT}


def verify(key, saved, spec):
    if (not saved or saved["ContentLength"] != spec["bytes"] or saved.get("ChecksumSHA256") != spec["s3_checksum_sha256"]
            or saved["Metadata"].get("sha256") != spec["sha256"]):
        raise ValueError("Object fails S3 checksum, length or source digest: "+key)


def authenticated_json(client, key, expected=None):
    p = params(BUCKET,SOURCE_ROOT+key)
    saved = client.get_object(**p,ChecksumMode="ENABLED")
    with saved["Body"] as body:
        data = body.read()
    digest = sha256(data)
    spec = {"bytes":len(data),"sha256":digest.hexdigest(),
            "s3_checksum_sha256":base64.b64encode(digest.digest()).decode()}
    verify(key,saved,spec)
    if expected is not None and expected != spec["sha256"]:
        raise ValueError("Catalogued manifest SHA differs: "+key)
    return json.loads(data),spec


def promote(client, key, spec, *, audit_only=False):
    source = params(BUCKET,SOURCE_ROOT+key)
    dest = params(PUBLIC,DEST_ROOT+key)
    native = head(client,source)
    verify(key,native,spec)
    prior = head(client,dest)
    if prior is not None or audit_only:
        verify(key,prior,spec)
        return
    options = {"CopySource":{"Bucket":BUCKET,"Key":source["Key"]},"CopySourceIfMatch":native["ETag"],
               "ExpectedSourceBucketOwner":ACCOUNT}
    settings = {"Metadata":{"sha256":spec["sha256"]},"ContentType":native.get("ContentType","application/octet-stream"),
                "CacheControl":"public,max-age=31536000,immutable"}
    checksum = spec["s3_checksum_sha256"]
    if "-" not in checksum:
        client.copy_object(**dest,**options,**settings, MetadataDirective="REPLACE",IfNoneMatch="*",ChecksumAlgorithm="SHA256")
    else:
        count = int(checksum.rsplit("-",1)[1])
        if count != (spec["bytes"]+PART_BYTES-1)//PART_BYTES:
            raise ValueError("Multipart size differs from the native writer: "+key)
        job = client.create_multipart_upload(**dest,**settings,ChecksumType="COMPOSITE",ChecksumAlgorithm="SHA256")["UploadId"]
        def copy_part(i):
            start = (i-1)*PART_BYTES
            stop = min(i*PART_BYTES,spec["bytes"])-1
            observed = client.upload_part_copy(**dest,**options, UploadId=job,PartNumber=i,
                                               CopySourceRange=f"bytes={start}-{stop}")["CopyPartResult"]
            return {"PartNumber":i,"ETag":observed["ETag"],"ChecksumSHA256":observed["ChecksumSHA256"]}
        try:
            with ThreadPoolExecutor(max_workers=6) as pool:
                parts = list(pool.map(copy_part,range(1,count+1)))
            composite = base64.b64encode(sha256(b"".join(base64.b64decode(p["ChecksumSHA256"]) for p in parts)).digest()).decode()
            if checksum != f"{composite}-{count}":
                raise ValueError("Server-side range copies differ from the native staging signature: "+key)
            client.complete_multipart_upload(**dest,UploadId=job,IfNoneMatch="*",MultipartUpload={"Parts":parts})
        except BaseException:
            client.abort_multipart_upload(**dest,UploadId=job)
            raise
    verify(key,head(client,dest),spec)


def registered_members(client, marker):
    """Resolve each run's producer-bound inventory and its authenticated registration token."""
    ledger, token = authenticated_json(client,marker)
    runs = ledger["runs"]
    if ledger["release"] != RELEASE:
        raise ValueError("Different native source release")
    if marker == "catalogue.json" and (set(runs) != TEN or runs["level202-r3000"]["face_field_ticks"] != 3000):
        raise ValueError("The complete ten-run catalogue and 3,000 face ticks are required")
    if marker == "supplementary.json" and (len(runs) != 1 or not all(re.fullmatch("level202-r[0-9]+",k) and k not in TEN for k in runs)):
        raise ValueError("The supplemental catalogue must attest one distinct Level 202 cut")
    manifests, inventory = {}, {}
    for key, card in runs.items():
        if card["manifest"] != key+"/manifest.json":
            raise ValueError(f"Unbound manifest for {key}")
        manifest, spec = authenticated_json(client,card["manifest"],card["manifest_sha256"])
        if manifest["run"] != key or manifest["release"] != RELEASE or len(manifest["files"]) != card["files"]:
            raise ValueError(f"Inconsistent native manifest for {key}")
        for name, fingerprint in manifest["files"].items():
            if (name in inventory or tuple(PurePosixPath(name).parts[:2]) != ("api",key) and not name.startswith(key+"/")
                    or name.startswith("/") or ".." in PurePosixPath(name).parts):
                raise ValueError("Run outside its immutable namespace: "+name)
            inventory[name] = fingerprint
        for name in ("rows.u8","electric.i8","neighbors.u32","electric-summary.json"):
            if f"{key}/material/{name}" not in inventory:
                raise ValueError("Required native measurement absent: "+key+"/"+name)
        manifests[card["manifest"]] = spec
    return runs, inventory, manifests, token


def publish(marker, *, audit_only=False):
    client = boto3.client("s3",region_name=REGION,config=Config(max_pool_connections=64,retries={"max_attempts":8,"mode":"standard"}))
    runs, inventory, manifests, token = registered_members(client,marker)
    with ThreadPoolExecutor(max_workers=12) as pool:
        def copy(entry):
            promote(client,*entry,audit_only=audit_only)
        for idx,_ in enumerate(pool.map(copy,inventory.items()),1):
            if idx%100==0:
                print(f"Verified {idx} of {len(inventory)} native objects",flush=True)
        list(pool.map(copy,manifests.items()))
    promote(client,marker,token,audit_only=audit_only)
    print(json.dumps({"release":RELEASE,"marker":marker,"sha256":token["sha256"],"runs":list(runs),
                      "verified_objects":len(inventory)+len(manifests)+1,"native_bytes":sum(f["bytes"] for f in inventory.values())}),flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("marker",choices=["catalogue.json","supplementary.json"])
    cli.add_argument("--audit-only",action="store_true")
    args = cli.parse_args()
    publish(args.marker,audit_only=args.audit_only)
