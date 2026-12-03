"""Publish the independently verified execution and observer controls for the electric release."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import base64
from datetime import datetime
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from time import monotonic, sleep

import boto3
from cryptography.hazmat.primitives import serialization
import numpy as np

from .. import RELEASE
from .electric_discovery import sign_discovery
from .electric_publish import SOURCE_ROOT, authenticated_json, params, promote, verify
from .electric_sources import ARCHIVE, SCHEMA, SCHEMA_MEMBER
from .electric_storage import BUCKET, REGION, upload, write_json, head
from .electric_triple_assay import sign_assay

LAW = Path(__file__).resolve().parents[1]
ANCHOR = LAW/"cloud/electric-audit-public-key.pem"
ANCHOR_SHA = "0a2e88c82e4d651ae5b2332672e9f70f6df8afe364c39a319f9a9f92c3f318f0"
READERS = {
    "observer_sample.py":"6d9944d09dbab8dad5575336a3a012acd4355d23e7dae3e96e1a721af34d0b25",
    "profile_matched.py":"82ed16c11016ff12533b365924f44d3d80ae2bab3ef42893658ef961e7dc8ce9",
    "verify_slice_graph.py":"65a55dc26568355ce0cd81d56976c9025a07dbba6cf0b3f639c0151d0afa97c5",
}


def download(client, key):
    remote = client.get_object(**params(BUCKET,key),ChecksumMode="ENABLED")
    if remote["ContentLength"] > 8 * 1024**2:
        raise ValueError("Expected a bounded, individual audit product")
    with remote["Body"] as body:
        data = body.read()
    if (len(data) != remote["ContentLength"]
            or base64.b64encode(sha256(data).digest()).decode() != remote.get("ChecksumSHA256")):
        raise ValueError("Audit artifact checksum differs: "+key)
    return data


def prepare(scratch, *, publish=False):
    client = boto3.client("s3",region_name=REGION)
    primary,_ = authenticated_json(client,"catalogue.json")
    extra,_ = authenticated_json(client,"supplementary.json")
    cards = primary["runs"] | extra["runs"]
    sources, source_spec = authenticated_json(client,'sources.json')
    if (sources['release'] != RELEASE or set(sources['sources']) != {ARCHIVE,'source/replay.md',SCHEMA}
            or sources['sources'][SCHEMA]['sha256'] != sources['scientific_files_sha256'][SCHEMA_MEMBER]):
        raise ValueError('Unbound acquisition schema or scientific source inventory')
    for source_name, source_file in sources['sources'].items():
        verify(source_name,head(client,params(BUCKET,SOURCE_ROOT+source_name)),source_file)
    extra_id, = extra["runs"]
    manifests = {run:authenticated_json(client,card["manifest"],card["manifest_sha256"])[0] for run,card in cards.items()}
    results = {}
    columns = {}
    private = f"runs/{RELEASE}/audits/"
    def get(name):
        data = download(client,private+name)
        results["audits/"+name] = data
        return data
    audited = {}
    for name in ("observer-samples-first-nine.json","observer-samples-level13.json",f"observer-samples-{extra_id}.json"):
        matched = json.loads(get(name))
        for run,counts in matched.items():
            if run in audited or counts["electric_sha256"] != manifests[run]["electric_sha256"]:
                raise ValueError("Endpoint audit scope differs from the native manifest")
            audited[run] = counts
    if set(audited) != set(cards):
        raise ValueError("Missing registered electric endpoint audits")
    storage_diagnostic = json.loads(get("level13-writeback/diagnostic.json"))
    storage_start = json.loads(get("level13-writeback/start.json"))
    storage_end = json.loads(get("level13-writeback/finish.json"))
    release_kernel = manifests["level13"]["native_kernel_sha256"]
    if (any(item["release"] != RELEASE or item["run"] != "level13" for item in (storage_diagnostic,storage_start,storage_end))
            or storage_start["producer_source_sha256"] != release_kernel or storage_end["producer_source_sha256"] != release_kernel
            or storage_start["native_output_bytes"] != manifests["level13"]["files"]["level13/material/rows.u8"]["bytes"]
            or storage_end["previous_vm_settings"] != storage_start["previous_vm_settings"]
            or storage_end["restored_vm_settings"] != storage_start["previous_vm_settings"]):
        raise ValueError("Whole-sphere operational writeback record differs from the committed calculation")
    control_sha = "3a9d66950851cea0fb897a32562d568906600a5d02f0c9cc4040e6fa5236bd04"
    control = download(client, f"runs/{RELEASE}/worker/{control_sha}.py")
    if sha256(control).hexdigest() != control_sha:
        raise ValueError("Whole-sphere operational control source changed")
    results["audits/replay/sphere_writeback.py"] = control
    sphere_io = {"diagnostic":"audits/level13-writeback/diagnostic.json","start":"audits/level13-writeback/start.json",
                 "finish":"audits/level13-writeback/finish.json","control_source":"audits/replay/sphere_writeback.py",
                 "restoration_verified":True}
    io = json.loads(download(client,f"runs/{RELEASE}/supplement-control/archive-transfer-start.json"))
    if io["native_run"] != extra_id:
        raise ValueError("Transfer timing belongs to a different domain")
    finish = client.head_object(**params(BUCKET,SOURCE_ROOT+"supplementary.json"))["LastModified"]
    started = datetime.fromisoformat(io["aws_staging_started_utc"])
    io.update(aws_private_marker_utc=finish.isoformat(),
              scientific_run_storage_stage_seconds_approx=round((finish-started).total_seconds(),3),
              staging_measurement="Wall time from first observation of the staging phase to the S3 timestamp of the authenticated supplemental marker. Phase observation resolves 0.5 s; S3 timestamps resolve 1 s.")
    if (finish-started).total_seconds() < 0:
        raise ValueError("Supplemental marker predates the native staging phase")
    transfer_name = "audits/"+extra_id+"-archive-io.json"
    results[transfer_name] = json.dumps(io,indent=2).encode()+b"\n"
    profile = json.loads(get("matched-cut-profiles.json"))
    if set(profile) != {"level202-r2582","level202-r3000"}:
        raise ValueError("Unexpected matched-cut replay timing scope")
    if not all(v["matched_material_geometry_electric_and_complete_prefix"] for v in profile.values()):
        raise ValueError("Matched scientific cuts fail the second complete execution")
    for run in ("level13","level202-r3000",extra_id):
        folder = run+"-signed-detector/"
        report = json.loads(get(folder+"signed-detector-summary.json"))
        bins = get(folder+"signed-detector-counts.npz")
        if (report["release"] != RELEASE or report["rows_sha256"] != manifests[run]["files"][run+"/material/rows.u8"]["sha256"]
                or report["reporting_owners"] != cards[run]["reporting_owners"] or sha256(bins).hexdigest() != report["bin_sha256"]):
            raise ValueError("Signed detector counts differ from registered native rows: "+run)
        with np.load(BytesIO(bins),allow_pickle=False) as rows:
            held, formed = rows["held"],rows["formed_idle"]
        if (held.shape!=(120,24,24,3) or formed.shape!=(3,3,3) or int(held[...,0].sum()) != report["held_signed_trials"]
                or np.any(held<0) or np.any(held[...,1:]>held[...,:1]) or np.any(formed<0)
                or np.any(formed[...,1:]>formed[...,:1])):
            raise ValueError("Raw and corrected signed detector bin denominators differ: "+run)
        columns[run] = {"summary":"audits/"+folder+"signed-detector-summary.json","counts":"audits/"+folder+"signed-detector-counts.npz",
                        "rows_sha256":report["rows_sha256"],"terminal_acquisitions":report["terminal_acquisitions"]}
    graph_audits = {}
    level202 = ("level202-r2582","level202-r3000",extra_id)
    def verify_inputs(run, inputs):
        expected = manifests[run]["files"]
        for name,digest in inputs.items():
            if expected[run+"/material/"+name]["sha256"] != digest:
                raise ValueError("Full native graph audit input differs: "+run+"/"+name)
    for run in level202:
        name = run+"-complete-graph.json"
        graph = json.loads(get(name))
        verify_inputs(run,graph["native_inputs_sha256"])
        if (graph["reader_sha256"] != READERS["verify_slice_graph.py"] or graph["counts"]["buffered_owners"] != cards[run]["owners"]
                or graph["counts"]["owner_charge_budgets"] != cards[run]["owners"]):
            raise ValueError("Incomplete Level 202 graph coverage")
        graph_audits[run] = "audits/"+name
    nested = {}
    for small,large in zip(level202[:-1],level202[1:]):
        name = small+"-to-"+large.split("-")[1]+"-overlap.json"
        audit = json.loads(get(name))
        verify_inputs(small,audit["earlier_inputs_sha256"])
        verify_inputs(large,audit["larger_inputs_sha256"])
        if (audit["reader_sha256"] != READERS["verify_slice_graph.py"]
                or audit["comparisons"]["matched_reporting_material_and_electric_rows"] != cards[small]["reporting_owners"]):
            raise ValueError("Incomplete Level 202 reporting-core overlap")
        nested[small+"-to-"+large] = "audits/"+name
    for name in ("level10.json","level10-native.npz","level10-journal.npz","level10-route.txt.gz",
                 "level10-electric.i8","level10-electric-summary.json"):
        get("level10-pointed/"+name)
    pointed = json.loads(results["audits/level10-pointed/level10.json"])
    for name,expected in pointed["archived_sha256"].items():
        if sha256(results["audits/level10-pointed/"+name]).hexdigest() != expected:
            raise ValueError("Pointed Level 10 physical calibration receipt differs")
    for name,digest in READERS.items():
        script=download(client,f"runs/{RELEASE}/worker/{digest}.py")
        if sha256(script).hexdigest()!=digest:
            raise ValueError("Independent scientific reader source changed")
        results["audits/replay/"+name]=script
    ldc_prefix = extra_id+"-defect-catalogue/"
    receipts = {"catalogue-files.json", "native-wiring-files.json", "formation-and-display-files.json",
                "benches-files.json", "lepton-assay-native-files.json"}
    deadline = monotonic() + 4 * 3600
    while receipts:
        for name in receipts.copy():
            if head(client, params(BUCKET, private + ldc_prefix + name)):
                receipts.remove(name)
        if receipts and monotonic() >= deadline:
            raise TimeoutError("Awaiting collider audit receipts " + ", ".join(sorted(receipts)))
        if receipts:
            sleep(30)
    defect_files = {}
    derived = {}
    for dataset,receipt_name,directory in (("catalogue","catalogue-files.json","catalogue/"),
                                           ("native_wiring","native-wiring-files.json","native-wiring/")):
        proof = json.loads(get(ldc_prefix+receipt_name))
        if proof["release"] != RELEASE or proof["run"] != extra_id or proof["native_run_manifest_sha256"] != cards[extra_id]["manifest_sha256"]:
            raise ValueError("A derived collider product uses other source data")
        scope = "audits/"+ldc_prefix+directory
        if any(not name.startswith(scope) or ".." in name.split("/") or name in defect_files for name in proof["files"]):
            raise ValueError("Collider audit file lies outside its signed dataset")
        defect_files.update(proof["files"])
        if dataset == "catalogue":
            if proof["counts"] != {key:proof["declared"][key] for key in ("footprints","seams","deliveries")}:
                raise ValueError("Collider SQLite census differs from its native release")
            derived[dataset] = {"manifest":scope+"catalogue.json","sha256":proof["catalogue_sha256"],
                                "verified_sqlite_files":proof["index_count"],"counts":proof["counts"]}
        else:
            verified = proof["verification"]
            if (proof["screen_planes"]!=24 or verified["archived_stations"]!=cards[extra_id]["owners"]
                    or verified["reporting_stations"]!=cards[extra_id]["reporting_owners"]):
                raise ValueError("Collider native station drawings fail full cut coverage")
            derived[dataset] = {"manifest":scope+"manifest.json","sha256":verified["manifest_sha256"],
                                "verification":scope+"wiring-verification.json","planes":24,
                                "station_count":verified["archived_stations"]}
    control = json.loads(get(ldc_prefix + "formation-and-display-files.json"))
    reader = control["verified"]
    source = cards[extra_id]["manifest_sha256"]
    catalogue = derived["catalogue"]
    if (control["run"] != extra_id or control["release"] != RELEASE or control["native_run_manifest_sha256"] != source
            or reader["registry_sha256"] != source or reader["catalogue_sha256"] != catalogue["sha256"]
            or reader["verifier_sha256"] != control["source_sha256"]["verify.py"]
            or any(reader["counts"][k] != n for k,n in catalogue["counts"].items())
            or not all(reader[k] for k in ("all_native_inputs_hash_verified","all_downloads_hash_verified",
                                           "opposite_face_walk_checked","all_core_formed_owners_accounted"))):
        raise ValueError("Independent native-formation audit differs from the production census")
    scope = "audits/" + ldc_prefix
    products = {scope+"catalogue-audit.json", scope+"screen-replay/manifest.json", scope+"screen-replay/tiles.bin"}
    if set(control["files"]) != products or control["files"][scope+"screen-replay/manifest.json"]["sha256"] != control["display_sha256"]:
        raise ValueError("Incomplete authenticated collider screen replay")
    defect_files.update(control["files"])
    derived["catalogue"]["independent_audit"] = scope+"catalogue-audit.json"
    derived["screen_replay"] = {"manifest":scope+"screen-replay/manifest.json","sha256":control["display_sha256"],
                               "inventory_records":control["tile_inventory"]}
    bench = json.loads(get(ldc_prefix + "benches-files.json"))
    bench_manifest = scope+"benches/manifest.json"
    if (bench["release"] != RELEASE or bench["run"] != extra_id or bench["native_run_manifest_sha256"] != source
            or bench["catalogue_sha256"] != catalogue["sha256"] or bench["encounters"] != sum(bench["by_kind"].values())
            or any(not name.startswith(scope+"benches/") or ".." in name.split("/") for name in bench["files"])
            or len(bench["files"]) != 3 or bench["files"][bench_manifest]["sha256"] != bench["bench_sha256"]):
        raise ValueError("Collider face/encounter reader uses a different scientific preparation")
    defect_files.update(bench["files"])
    derived["benches"] = {"manifest":bench_manifest, "sha256":bench["bench_sha256"],
                         "faces":bench["faces"], "encounters":bench["encounters"], "by_kind":bench["by_kind"]}
    registration = sign_discovery(client,scratch,extra_id,manifests[extra_id],source,defect_files,reader["counts"],catalogue["sha256"])
    defect_files.update(registration)
    discoveries = {}
    electrode_assays = {}
    key = serialization.load_pem_public_key(ANCHOR.read_bytes())
    for run in level202:
        namespace = "audits/"+run+"-defect-catalogue/"
        name = namespace+"discovery.json"
        document, identity = authenticated_json(client,name)
        if document["native_manifest_sha256"] != cards[run]["manifest_sha256"] or document["run"] != run:
            raise ValueError("Signed collider discovery refers to a different run manifest")
        signature = download(client,SOURCE_ROOT+namespace+"discovery.ed25519")
        key.verify(signature,download(client,SOURCE_ROOT+name))
        discoveries[run] = {"manifest":name,"sha256":identity["sha256"],"signature":namespace+"discovery.ed25519"}
        defect_files.update(document["files"])
        for suffix in ("discovery.json","discovery.ed25519","discovery-public-key.pem"):
            remote = namespace+suffix
            saved = head(client,params(BUCKET,SOURCE_ROOT+remote))
            defect_files[remote] = {"bytes":saved["ContentLength"],"sha256":saved["Metadata"]["sha256"],
                                    "s3_checksum_sha256":saved["ChecksumSHA256"]}
        if run==extra_id:
            survey = json.loads(get(ldc_prefix+"lepton-assay-native-files.json"))
            if survey["native_run_manifest_sha256"]!=source or survey["catalogue_sha256"]!=catalogue["sha256"]:
                raise ValueError("Additional same-cut electrode readings use a different catalogue")
            readers = LAW/"openwave/flux_settling_20261203/small_slice_leptons"
            for filename, digest in survey["source_sha256"].items():
                if filename not in {"measure.py","verify.py","discriminator.py"} or sha256((readers/filename).read_bytes()).hexdigest()!=digest:
                    raise ValueError("Identified scientific reader differs from the enrolled program")
                remote = namespace+"assays/replay/"+filename
                survey["files"][remote] = upload(client,BUCKET,SOURCE_ROOT+remote,readers/filename)
            sign_assay(client,scratch,run,document,identity["sha256"],survey["source_sha256"],survey["files"])
        assay_path = namespace+"assays/lepton-triple.json"
        assay, proof = authenticated_json(client,assay_path)
        signature_path = namespace+"assays/lepton-triple.ed25519"
        key.verify(download(client,SOURCE_ROOT+signature_path),download(client,SOURCE_ROOT+assay_path))
        if assay["discovery_sha256"] != identity["sha256"]:
            raise ValueError("Scientific assay signature refers to another collider branch")
        defect_files.update(assay["files"])
        defect_files[assay_path] = proof
        signed = head(client,params(BUCKET,SOURCE_ROOT+signature_path))
        defect_files[signature_path] = {"bytes":signed["ContentLength"],"sha256":signed["Metadata"]["sha256"],
                                        "s3_checksum_sha256":signed["ChecksumSHA256"]}
        electrode_assays[run] = {"manifest":assay_path,"sha256":proof["sha256"],"signature":signature_path}
    def check_derived(item):
        name,spec=item
        verify(name,head(client,params(BUCKET,SOURCE_ROOT+name)),spec)
    with ThreadPoolExecutor(max_workers=12) as pool:
        list(pool.map(check_derived,defect_files.items()))
    public_key = ANCHOR.read_bytes()
    if sha256(public_key).hexdigest() != ANCHOR_SHA:
        raise ValueError("Unregistered audit verification key")
    results["audits/public-key.pem"] = public_key
    files = dict(defect_files)
    dest = scratch/"signed-audits"
    dest.mkdir(exist_ok=True)
    for name,data in results.items():
        out=dest/name
        out.parent.mkdir(parents=True,exist_ok=True)
        out.write_bytes(data)
        files[name]=upload(client,BUCKET,SOURCE_ROOT+name,out)
    index = {"schema":"oph.reciprocal-seam.observations.audits.v1","release":RELEASE,
             "scientific_source_register":{"manifest":"sources.json","sha256":source_spec['sha256'],"native_layout":SCHEMA},
             "verified_manifests_sha256":{k:v["manifest_sha256"] for k,v in cards.items()},
             "sampled_native_observers":sum(m["owners"] for m in audited.values()),"runs":audited,
             "fresh_defect_catalogue":{"run":extra_id,"native_manifest_sha256":cards[extra_id]["manifest_sha256"],**derived},
             "complete_level202_discoveries":discoveries,
             "three_site_electrode_observations":electrode_assays,
             "signed_detector_surveys":columns,"complete_level202_graphs":graph_audits,"nested_level202_comparisons":nested,
             "supplemental_storage_timing":transfer_name,"level13_operational_writeback":sphere_io,"files":files,
             "index_signature":{"algorithm":"Ed25519","file":"audits.ed25519","verification_key":"audits/public-key.pem",
                                "pem_sha256":ANCHOR_SHA,"input":"exact downloaded audits.json bytes"}}
    index_path = dest/"audits.json"
    write_json(index_path,index)
    key = serialization.load_pem_private_key((scratch/"audit-signing-key.pem").read_bytes(),password=None)
    signature = key.sign(index_path.read_bytes())
    serialization.load_pem_public_key(public_key).verify(signature,index_path.read_bytes())
    sig_path = dest/"audits.ed25519"
    sig_path.write_bytes(signature)
    files = {**files,"audits.ed25519":upload(client,BUCKET,SOURCE_ROOT+"audits.ed25519",sig_path),
             "audits.json":upload(client,BUCKET,SOURCE_ROOT+"audits.json",index_path)}
    if publish:
        def transfer(entry):
            promote(client,*entry)
        with ThreadPoolExecutor(max_workers=12) as pool:
            list(pool.map(transfer,((k,v) for k,v in files.items() if k!="audits.json")))
        promote(client,"audits.json",files["audits.json"])
    print(json.dumps({"sha256":files["audits.json"]["sha256"],"public_key_sha256":ANCHOR_SHA,
                      "sampled_observers":index["sampled_native_observers"],"objects":len(files)}))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("scratch",type=Path)
    cli.add_argument("--publish",action="store_true")
    args=cli.parse_args()
    prepare(args.scratch,publish=args.publish)
