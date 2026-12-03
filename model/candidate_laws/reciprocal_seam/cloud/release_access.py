"""Publish the electric release via its archive distribution and retire superseded public paths."""

import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

BUCKET = "oph-model-sim-universe-20261123"
ACCOUNT = "484819296236"
DIST = "EFBZ4NO2D1P4M"
RELEASE = "20261203-electric-seams-v1"
BASE = "local-replays/joined-law/"
NEW_SID = "AllowReciprocalSeamElectric20261203ViaAtlasOAC"
OLD = {
    "AllowJoinedLaw20261201V1ReadViaAtlasOAC": "20261201-v1/",
    "AllowReciprocalSeam20261201CoupledV2ReadViaAtlasOAC": "20261201-coupled-v2/",
    "AllowReciprocalSeam20261201V3ObservationsReadViaAtlasOAC": "20261201-versioned-v3/observations/",
}
API = "https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com"


def aws(*args):
    return subprocess.check_output(["aws", *args, "--region", "us-east-1", "--output", "json"])


def policy():
    data = aws("s3api", "get-bucket-policy", "--bucket", BUCKET, "--expected-bucket-owner", ACCOUNT)
    return json.loads(json.loads(data)["Policy"])


def grant(sid, path):
    return {"Sid": sid, "Effect": "Allow", "Principal": {"Service": "cloudfront.amazonaws.com"},
            "Action": "s3:GetObject", "Resource": f"arn:aws:s3:::{BUCKET}/{BASE}{path}*",
            "Condition": {"StringEquals": {"AWS:SourceArn": f"arn:aws:cloudfront::{ACCOUNT}:distribution/{DIST}"}}}


def enable_browser_reads():
    # The distribution uses signed S3 access. Only public response headers change.
    policy_id = "5cc3b908-e619-4b99-88e5-2cf7f45965bd"
    cors = json.loads(aws("cloudfront","get-response-headers-policy","--id",policy_id))
    cors = cors["ResponseHeadersPolicy"]["ResponseHeadersPolicyConfig"]["CorsConfig"]
    if (cors["AccessControlAllowCredentials"] or cors["AccessControlAllowOrigins"]["Items"] != ["*"]
            or "*" not in cors["AccessControlExposeHeaders"]["Items"]):
        raise ValueError("Managed policy does not support anonymous archive byte ranges")
    distribution = json.loads(aws("cloudfront","get-distribution-config","--id",DIST))
    config = distribution["DistributionConfig"]
    behaviors = config["CacheBehaviors"]
    root = next(b for b in behaviors["Items"] if b["PathPattern"] == "local-replays/*")
    origin = next(o for o in config["Origins"]["Items"] if o["Id"] == root["TargetOriginId"])
    if (origin["DomainName"] != BUCKET+".s3.us-east-1.amazonaws.com" or origin["OriginPath"] != ""
            or not origin.get("OriginAccessControlId") or set(root["AllowedMethods"]["Items"]) != {"GET","HEAD"}):
        raise ValueError("Unexpected archive root, access control or methods")
    # Retain the original release-specific caching settings. Object keys are
    # relative to the bucket root used by the existing local-replays/* origin.
    default = config["DefaultCacheBehavior"]
    entry = {**default, "TargetOriginId":origin["Id"], "PathPattern":BASE+RELEASE+"/observations/*",
             "ResponseHeadersPolicyId":policy_id}
    # The complete 48-byte sphere array exceeds CloudFront's 50 GB cache limit.
    # A zero-TTL behavior permits full GET as well as bounded single-row GETs.
    full_array = {**entry, "PathPattern":BASE+RELEASE+"/observations/level13/material/rows.u8",
                  "CachePolicyId":"4135ea2d-6df8-44a3-9df3-4b5a84be39ad"}
    cache = json.loads(aws("cloudfront","get-cache-policy","--id",full_array["CachePolicyId"]))
    if cache["CachePolicy"]["CachePolicyConfig"]["MaxTTL"] != 0:
        raise ValueError("Large download policy must support cache bypass")
    desired = [full_array,entry]
    for behavior in desired:
        matches = [e for e in behaviors["Items"] if e["PathPattern"] == behavior["PathPattern"]]
        earlier = {**behavior, "TargetOriginId":"strict-l13-20261126-v1"}
        if matches and matches not in ([behavior], [earlier]):
            raise ValueError("Another archive behavior already occupies this release path")
    paths = {e["PathPattern"] for e in desired}
    updated_items = desired+[e for e in behaviors["Items"] if e["PathPattern"] not in paths]
    if updated_items != behaviors["Items"]:
        behaviors["Items"] = updated_items
        behaviors["Quantity"] = len(updated_items)
        with TemporaryDirectory() as folder:
            path = Path(folder)/"distribution.json"
            path.write_text(json.dumps(config))
            updated = json.loads(aws("cloudfront","update-distribution","--id",DIST,
                                     "--if-match",distribution["ETag"],"--distribution-config","file://"+str(path)))
        if updated["Distribution"]["DistributionConfig"]["CacheBehaviors"]["Items"][:2] != desired:
            raise RuntimeError("CloudFront returned different archive routing")
    print("Verified full-sphere download and browser range-read behaviors")



def apply(retire):
    before = policy()
    entries = list(before["Statement"])
    new = grant(NEW_SID, RELEASE+"/observations/")
    for entry in entries:
        sid = entry.get("Sid")
        if sid in OLD and entry != grant(sid, OLD[sid]):
            raise ValueError("Unexpected scope for " + sid)
        if sid == NEW_SID and entry != new:
            raise ValueError("Unexpected scope for new archive grant")
    if new not in entries:
        entries.append(new)
    if retire:
        for path in ("/v3", "/v2/level202/rows/0?round=2"):
            with urlopen(API+path, timeout=30) as f:
                if json.load(f).get("release") != RELEASE:
                    raise ValueError("Active archive reader has not switched")
        entries = [e for e in entries if e.get("Sid") not in OLD]
    after = {**before, "Statement": entries}
    if after != before:
        with TemporaryDirectory() as folder:
            path = Path(folder)/"policy.json"
            path.write_text(json.dumps(after))
            if policy() != before:
                raise RuntimeError("Bucket policy changed during update")
            aws("s3api", "put-bucket-policy", "--bucket", BUCKET, "--expected-bucket-owner", ACCOUNT,
                "--policy", "file://"+str(path))
    if policy() != after:
        raise RuntimeError("Readback differs from requested bucket policy")
    if retire:
        paths = ["/"+BASE+p+"*" for p in OLD.values()]
        request = {"Paths": {"Quantity": len(paths), "Items": paths}, "CallerReference": RELEASE+"-retire-v1"}
        response = aws("cloudfront", "create-invalidation", "--distribution-id", DIST,
                       "--invalidation-batch", json.dumps(request))
        print(json.loads(response)["Invalidation"]["Id"])
    print("Verified release download grant" + (" and retirement of three old grants" if retire else ""))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retire", action="store_true", help="retire public access after the live API cutover")
    parser.add_argument("--browser", action="store_true", help="expose byte ranges to browser readers of the new release")
    args = parser.parse_args()
    if args.browser:
        enable_browser_reads()
    else:
        apply(args.retire)
