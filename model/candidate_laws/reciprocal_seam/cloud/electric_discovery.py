"""Register a completely observed Level 202 discovery catalogue at its immutable per-run URL."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest, sha256
import gzip
import json
from pathlib import Path, PurePosixPath
import sqlite3

import boto3
from botocore.config import Config
from cryptography.hazmat.primitives import serialization

from .. import RELEASE
from .electric_publish import SOURCE_ROOT, authenticated_json, promote
from .electric_storage import BUCKET, REGION, upload, write_json

RUNS = {"level202-r2582", "level202-r3000", "level202-r7904"}
CDN = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/"
KEY = Path(__file__).with_name("electric-audit-public-key.pem")
KEY_SHA = "0a2e88c82e4d651ae5b2332672e9f70f6df8afe364c39a319f9a9f92c3f318f0"
NAMES = {"catalogue":"catalogue/catalogue.json", "independent_audit":"catalogue-audit.json",
         "native_wiring":"native-wiring/manifest.json", "screen_replay":"screen-replay/manifest.json",
         "benches":"benches/manifest.json"}


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def sign_discovery(client, scratch, run, native, native_sha, files, counts, acquisition_sha, *, publish=False):
    if run not in RUNS or native["release"] != RELEASE or native["run"] != run:
        raise ValueError("Unregistered native cut")
    scope = f"audits/{run}-defect-catalogue/"
    if any(not path.startswith(scope) or ".." in PurePosixPath(path).parts for path in files):
        raise ValueError("Discovery asset escapes its native archive")
    products = {label:{"path":scope+name, "sha256":files[scope+name]["sha256"]} for label,name in NAMES.items()}
    records = dict(sorted(files.items()))
    if digest(KEY) != KEY_SHA:
        raise ValueError("Registered Ed25519 key differs")
    registration = {"schema":"oph.reciprocal-seam.ldc.discovery.v1", "release":RELEASE, "run":run,
                    "native_manifest":run+"/manifest.json", "native_manifest_sha256":native_sha,
                    "complete_reporting_core":True, "reporting_owners":native["reporting_owners"],
                    "buffered_owners":native["owners"], "counts":counts,
                    "scientific_acquisition_catalogue_sha256":acquisition_sha, "products":products,
                    "files":records, "signature":{"algorithm":"Ed25519","path":scope+"discovery.ed25519",
                    "public_key":scope+"discovery-public-key.pem","public_key_pem_sha256":KEY_SHA,
                    "input":"exact downloaded discovery.json bytes"}}
    local = scratch / (run+"-signed-discovery")
    local.mkdir(exist_ok=True, parents=True)
    doc = local/"discovery.json"
    write_json(doc, registration)
    private = serialization.load_pem_private_key((scratch/"audit-signing-key.pem").read_bytes(),password=None)
    sig = private.sign(doc.read_bytes())
    serialization.load_pem_public_key(KEY.read_bytes()).verify(sig,doc.read_bytes())
    sidecar = local/"discovery.ed25519"
    sidecar.write_bytes(sig)
    bindings = {scope+name:upload(client,BUCKET,SOURCE_ROOT+scope+name,src)
                for name,src in (("discovery-public-key.pem",KEY),("discovery.ed25519",sidecar),("discovery.json",doc))}
    if publish:
        def transfer(entry):
            promote(client,*entry)
        with ThreadPoolExecutor(max_workers=12) as pool:
            list(pool.map(transfer,records.items()))
        for name in ("discovery-public-key.pem","discovery.ed25519","discovery.json"):
            promote(client,scope+name,bindings[scope+name])
    return bindings


def local_registration(run, scratch, directory, wiring, *, publish=False):
    if run not in {"level202-r2582", "level202-r3000"}:
        raise ValueError("The local small-cut publication takes a completed historical-size cut")
    client = boto3.client("s3",region_name=REGION,config=Config(max_pool_connections=48,retries={"max_attempts":8,"mode":"standard"}))
    native, token = authenticated_json(client, run+"/manifest.json")
    native_sha = token["sha256"]
    scope = "audits/"+run+"-defect-catalogue/"
    catalogue_path = directory / "catalogue/catalogue.json"
    catalogue = read(catalogue_path)
    catalogue_sha = digest(catalogue_path)
    independent = read(directory/"catalogue-audit.json")
    screen = read(directory/"screen-replay/manifest.json")
    benches = read(directory/"benches/manifest.json")
    wires = read(wiring/"manifest.json")
    wire_audit = read(wiring/"wiring-verification.json")
    items = {}
    def add(name, local, expected):
        if name in items or digest(local) != expected:
            raise ValueError("Discovery source digest differs at "+name)
        items[name] = local
    if any(p.get("run")!=run or p.get("release")!=RELEASE for p in (catalogue, independent, screen, benches, wires)):
        raise ValueError("Collider products disagree on the observed cut")
    if (catalogue["partial_pilot"] or catalogue["products_base"]!=CDN+scope+"catalogue/"
            or catalogue["source_hashes"]["registry_sha256"] != native_sha
            or independent["registry_sha256"] != native_sha or benches["registry_sha256"] != native_sha
            or any(p["catalogue_sha256"]!=catalogue_sha for p in (independent, screen, benches))):
        raise ValueError("Catalogue, finite benches, full native verifier and screen use different acquisitions")
    for group in (catalogue["source_hashes"]["files"], benches["input_sha256"], wires["boards"]["l202"]["input_sha256"]):
        for name, value in group.items():
            if native["files"][run+"/material/"+name]["sha256"] != value:
                raise ValueError("Native file differs from a discovered product "+name)
    if not all(independent[k] for k in ("opposite_face_walk_checked","all_core_formed_owners_accounted",
                                        "all_downloads_hash_verified","all_native_inputs_hash_verified")):
        raise ValueError("Incomplete independent discovery audit")
    counts = independent["counts"]
    board = screen["boards"]["l202"]
    if (any(counts[k]!=catalogue["meta"]["totals"][k] for k in ("footprints","seams","deliveries"))
            or board["footprints"] != counts["footprints"] or board["formation_seams"] != counts["seams"]
            or board["supplemental_stations"] != counts["unmapped_owners"]
            or wires["bytes_per_cell"] != 24 or wire_audit["archived_stations"] != native["owners"]
            or wire_audit["reporting_stations"] != native["reporting_owners"] or wire_audit["manifest_sha256"] != digest(wiring/"manifest.json")):
        raise ValueError("Collider draws do not cover the full native cut")
    for label, name in NAMES.items():
        local = wiring/"manifest.json" if label=="native_wiring" else directory/name
        add(name,local,digest(local))
    add("native-wiring/wiring-verification.json",wiring/"wiring-verification.json",digest(wiring/"wiring-verification.json"))
    add("native-wiring/tiles.bin",wiring/"tiles.bin",wires["pack"]["sha256"])
    add("screen-replay/tiles.bin",directory/"screen-replay/tiles.bin",screen["pack"]["sha256"])
    refs = [*catalogue["parts"],catalogue["search"],*catalogue["routes"].values(),catalogue["unmapped"]]
    if independent["shards"] != len(catalogue["parts"]) or sum(ref["count"] for ref in catalogue["parts"])!=counts["footprints"]:
        raise ValueError("Scientific query shards have incomplete coverage")
    for ref in refs:
        add("catalogue/"+ref["file"],directory/"catalogue"/ref["file"],ref["compressed_sha256"])
    for ref in catalogue["parts"]:
        database = sqlite3.connect(":memory:")
        try:
            raw = gzip.decompress((directory/"catalogue"/ref["file"]).read_bytes())
            if sha256(raw).hexdigest()!=ref["sha256"]:
                raise ValueError("Expanded discovery SQLite digest changed")
            database.deserialize(raw)
            columns = {row[1] for row in database.execute("PRAGMA table_info(footprints)")}
            if "zero_primary_transfer_strict_seams" not in columns or "quiet_primary_transfers" in columns:
                raise ValueError("Physical SQLite fixture mislabels zero-transfer strict formations")
        finally:
            database.close()
    add("benches/"+benches["faces"]["file"],directory/"benches"/benches["faces"]["file"],benches["faces"]["sha256"])
    add("benches/"+benches["encounters"]["file"],directory/"benches"/benches["encounters"]["file"],benches["encounters"]["compressed_sha256"])
    if benches["encounters"]["records"]!=sum(benches["encounters"]["by_kind"].values()) or benches["faces"]["records"] < 2:
        raise ValueError("Invalid reader bench denominator")
    seen = 0
    with (directory/"screen-replay/tiles.bin").open("rb") as stream:
        for packed,n,zipped,wire,expanded,offset in board["tiles"].values():
            if packed!="tiles.bin" or stream.tell()!=offset:
                raise ValueError("Collider tile-directory offset differs")
            block=stream.read(zipped)
            raw=gzip.decompress(block)
            if sha256(block).hexdigest()!=wire or sha256(raw).hexdigest()!=expanded or len(json.loads(raw))!=n:
                raise ValueError("Collider tile inventory differs")
            seen+=n
        if stream.read(1) or seen!=counts["footprints"]+counts["unmapped_owners"]:
            raise ValueError("Incomplete full screen discovery")
    prior = directory/"acquisition-catalogue.json"
    acquisition = digest(prior) if prior.exists() else catalogue_sha
    if prior.exists():
        original=read(prior)
        original["products_base"]=catalogue["products_base"]
        if original!=catalogue:
            raise ValueError("Unregistered changes to scientific catalogue")
        add("acquisition-catalogue.json",prior,acquisition)
    def stage(entry):
        name,local=entry
        key=scope+name
        return key,upload(client,BUCKET,SOURCE_ROOT+key,local)
    with ThreadPoolExecutor(max_workers=10) as pool:
        verified=dict(pool.map(stage,sorted(items.items())))
    bindings=sign_discovery(client,scratch,run,native,native_sha,verified,counts,acquisition,publish=publish)
    print(json.dumps({"run":run,"catalogue_sha256":catalogue_sha,"native_sha256":native_sha,"counts":counts,
                      "registration_sha256":bindings[scope+"discovery.json"]["sha256"],"files":len(verified),
                      "face_records":benches["faces"]["records"],"quiet_contacts":benches["encounters"]["records"]}),flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("run")
    for name in ("scratch","directory","wiring"):
        cli.add_argument(name,type=Path)
    cli.add_argument("--publish",action="store_true")
    args=cli.parse_args()
    local_registration(args.run,args.scratch,args.directory,args.wiring,publish=args.publish)
