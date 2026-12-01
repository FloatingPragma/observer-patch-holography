"""Index the published Level 13 selected journal and verify high-version anonymous queries."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
import time
from urllib.error import HTTPError
from urllib.request import urlopen

import boto3
from botocore.exceptions import ClientError

from reader_publish import BUCKET, send


ACCOUNT = "484819296236"
RELEASE = "20261201-versioned-v3"
PRIVATE = "oph-lss202-484819296236-us-east-1"
PUBLIC_PREFIX = f"local-replays/joined-law/{RELEASE}/observations/level13/"
STAGED_PREFIX = f"runs/{RELEASE}/level13/"
HERE = Path(__file__).resolve().parent
API = "https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level13"


def checksum(path):
    with path.open("rb") as fp:
        return hashlib.file_digest(fp,"sha256").hexdigest()


def wait_for(s3, bucket, prefix, deadline):
    while time.monotonic()<deadline:
        try:
            r = s3.get_object(Bucket=bucket,Key=prefix+"manifest.json",ExpectedBucketOwner=ACCOUNT)
            return json.loads(r["Body"].read())
        except ClientError as e:
            if e.response["ResponseMetadata"]["HTTPStatusCode"] not in (403,404):
                raise
            time.sleep(20)
    raise TimeoutError("No verified complete-sphere publication within the requested interval")


def run(work, python, hours):
    deadline = time.monotonic()+hours*3600
    client = boto3.client("s3",region_name="us-east-1")
    manifest = wait_for(client,PRIVATE,STAGED_PREFIX,deadline)
    if (manifest["release"]!=RELEASE or manifest["reporting_owners"]!=20*4**13
            or not manifest["closure_certified"]):
        raise ValueError("Incomplete selected sphere journal")
    names = {x["key"]:x for x in manifest["files"]}
    for name in ("level13-observer0.json","level13-observer0-journal.npz"):
        dest = work/name
        if not dest.exists() or checksum(dest) != names[name]["sha256"]:
            with dest.with_suffix(".partial").open("wb") as fp:
                client.download_fileobj(PRIVATE,STAGED_PREFIX+name,fp,ExtraArgs={"ExpectedBucketOwner":ACCOUNT})
            dest.with_suffix(".partial").replace(dest)
        if checksum(dest) != names[name]["sha256"] or dest.stat().st_size != names[name]["bytes"]:
            raise ValueError("Staged object differs from the deposited recording")
    receipt = work/"level13-observer0.json"
    original = json.loads(receipt.read_text())
    completed = work/"verified-bands"
    if not completed.exists():
        with TemporaryDirectory(prefix="building-",dir=work) as scratch:
            dest = Path(scratch)/"data"
            subprocess.run([python,"-B",HERE/"reader_bands.py",receipt,work/original["journal"],dest],
                           check=True)
            dest.replace(completed)
    bands = json.loads((completed/"bands.json").read_text())
    if (bands["source_sha256"] != original["journal_file_sha256"] or bands["origin_count"] != original["origin_count"]
            or bands["seal_version"] != original["seal_version"]):
        raise ValueError("Version index differs from the measured closure")
    public = wait_for(client,BUCKET,PUBLIC_PREFIX,deadline)
    if public != manifest:
        raise ValueError("Public and staged archives differ")

    def publish(item):
        name, props = item
        if not re.fullmatch(r"band-[0-9]{5}\.(bin|idx|json)",name):
            raise ValueError("Unrecognized range-index member")
        send(client,completed/name,"level13/"+name,props["bytes"],props["sha256"])
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(publish,bands["files"].items()))
    p = completed/"bands.json"
    send(client,p,"level13/bands.json",p.stat().st_size,checksum(p))
    print("Published verified ranges for",bands["origin_count"],"recordings.",flush=True)
    last = bands["last_exact_version"]
    peak = original["origins_per_update"]["first_peak_version"]
    versions = [0,peak,last,bands["seal_version"]]
    checked = []
    for version in versions:
        for _ in range(15):
            try:
                with urlopen(API+f"/journal/{version}?limit=128",timeout=35) as r:
                    response=json.load(r)
                break
            except HTTPError as e:
                if e.code not in (422,429,503):
                    raise
                time.sleep(6)
        else:
            raise TimeoutError("Indexed version did not become available anonymously")
        expected = {0:1,peak:original["origins_per_update"]["peak_count"],
                    last:original["origins_per_update"]["last_productive_count"],bands["seal_version"]:0}
        if (response["matched_readings"] != expected[version] or response["seal_version"] != bands["seal_version"]
                or response["observer"] != "0"):
            raise ValueError("Public query differs from the closure measurements")
        if version == last:
            # The evaluator picks the lowest-address most distant origin.
            first = response["readings"][0]
            if (int(first["origin"]) != original["deepest_origin_key_offset"]
                    or first["observed_sharp_load"] != original["deepest_origin_load"]):
                raise ValueError("Farthest measured load differs from the registered forward replay")
        checked.append({"version":version,"matched_readings":response["matched_readings"],
                        "first":response["readings"][:1]})
    outcome = {"release":RELEASE,"archive_sha256":bands["source_sha256"],"origin_count":bands["origin_count"],
               "published_index_bytes":sum(x["bytes"] for x in bands["files"].values()),"public_api":API,
               "public_checks":checked}
    (work/"public-query-verification.json").write_text(json.dumps(outcome,indent=2)+"\n")
    print(json.dumps(outcome),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--numpy-python", default="python3")
    parser.add_argument("--hours",type=float,default=4.5)
    args = parser.parse_args()
    args.folder.mkdir(parents=True,exist_ok=True)
    with (args.folder/".reader-band-lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(args.folder,args.numpy_python,args.hours)
