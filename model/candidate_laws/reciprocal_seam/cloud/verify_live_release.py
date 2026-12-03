"""Cross-check the public API, download manifests, native cuts and independent clocks."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys
from time import sleep
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from cryptography.hazmat.primitives.serialization import load_pem_public_key

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"coupled"))
from coupled_decode import decode_record

RELEASE = "20261203-electric-seams-v1"
API = "https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com"
CDN = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"+RELEASE+"/observations/"
EXPECTED = {f"level{i}" for i in (1,2,3,4,8,10,13)} | {
    "level15-patch","level202-r2582","level202-r3000","level202-r7904"}


def get(url):
    for attempt in range(5):
        try:
            with urlopen(url,timeout=45) as response:
                return response.read()
        except HTTPError as error:
            if attempt == 4 or error.code not in (429, 500, 502, 503, 504):
                raise
            error.close()
            sleep(2 ** attempt)


def document(url):
    return json.loads(get(url))


def check_download(item):
    name, expected = item
    request = Request(CDN+name, method="HEAD", headers={"Origin":"https://floatingpragma.ai"})
    with urlopen(request, timeout=45) as response:
        if (response.status != 200 or int(response.headers["Content-Length"]) != expected["bytes"]
                or response.headers.get("x-amz-meta-sha256") != expected["sha256"]
                or response.headers.get("Access-Control-Allow-Origin") not in ("*", "https://floatingpragma.ai")):
            raise ValueError("Incorrect public download length, digest or access: "+name)
    if expected["bytes"] <= 131072 and sha256(get(CDN+name)).hexdigest() != expected["sha256"]:
        raise ValueError("Small public download bytes differ: "+name)
    return expected["bytes"]


def span(path,start,size):
    request = Request(CDN+path,headers={"Origin":"https://ldc.floatingpragma.ai",
                                        "Range":f"bytes={start}-{start+size-1}"})
    with urlopen(request,timeout=45) as f:
        if (f.status != 206 or not f.headers.get("Content-Range","").startswith(f"bytes {start}-{start+size-1}/")
                or f.headers.get("Access-Control-Allow-Origin") not in ("*", "https://ldc.floatingpragma.ai")):
            raise ValueError("Archive did not supply a browser-readable range")
        data = f.read(size+1)
    if len(data)!=size:
        raise ValueError("Unexpected archive range length")
    return data


def run_check(item):
    run, entry = item
    raw = get(CDN+entry["manifest"])
    if sha256(raw).hexdigest()!=entry["manifest_sha256"]:
        raise ValueError(run+" manifest digest mismatch")
    manifest = json.loads(raw)
    coverage = document(API+"/v3/"+run)
    if manifest["release"]!=RELEASE or coverage["release"]!=RELEASE:
        raise ValueError(run+" release changed")
    if not coverage["download"].startswith(CDN+run+"/"):
        raise ValueError(run+" wrong download")
    root = run+"/material/"
    index = struct.unpack("<I",span("api/"+run+"/reporting-indices.u32",0,4))[0] if "-" in run else 0
    material_bytes = span(root+"rows.u8",index*48,48)
    flux = struct.unpack("<8b",span(root+"electric.i8",index*8,8))
    for cut in (0,1,2):
        row = document(f"{API}/v3/{run}/rows/0?round={cut}")
        if (row["release"]!=RELEASE or row["record"]!=decode_record(material_bytes, schema={"row_bytes":48}, round_cut=cut)
                or row["electric"]["initial_charge"]!=flux[5]):
            raise ValueError(run+" wrong archived preparation")
        if cut >= 1:
            measured = {s["slot"]:s["outward_change"] for s in row["electric"]["seams"]}
            expected = {i:v for i,v in enumerate(flux[:3]) if v!=-128}
            if measured!=expected or sum(measured.values())!=flux[6]-flux[5]:
                raise ValueError(run+" primary seam or charge mismatch")
    addr = row["observer"]
    direct = document(f"{API}/v3/{run}/observers/{addr}?round=2")
    if direct!=row:
        raise ValueError(run+" reporting ordinal disagrees with native address")
    if run in ("level13","level202-r2582"):
        alias="level13" if run=="level13" else "level202"
        info = document(f"{API}/v2/{alias}")
        if (info["release"] != RELEASE or info["manifest"] != CDN+entry["manifest"]
                or info["owners"] != manifest["reporting_owners"]
                or info["provenance"]["electric_sha256"] != manifest["electric_sha256"]):
            raise ValueError("Older public coverage diverges from "+run)
        legacy = document(f"{API}/v2/{alias}/observers/{addr}?round=2")
        by_rank = document(f"{API}/v2/{alias}/rows/0?round=2")
        if (legacy["release"]!=RELEASE or legacy["row"]!=0 or legacy["electric"]!=row["electric"]
                or legacy["record"]!=row["record"] or len(legacy["gateways"])!=3 or by_rank != legacy):
            raise ValueError("Older public endpoint diverges from "+run)
    journal = document(f"{API}/v3/{run}/journal/0?limit=1")
    if (journal["release"]!=RELEASE or len(journal["readings"])!=1
            or journal["readings"][0]["origin"]!=journal["observer"]):
        raise ValueError(run+" home journal disagrees")
    by_observer = document(f"{API}/v3/{run}/observers/{journal['observer']}/journal/0?limit=1")
    if by_observer != journal:
        raise ValueError(run+" selected and addressed journals disagree")
    if run in {"level1", "level2", "level3", "level4"}:
        other = document(f"{API}/v3/{run}/observers/1/journal/0?limit=1")
        if other["observer"] != "1" or other["readings"][0]["origin"] != "1" or other["release"] != RELEASE:
            raise ValueError(run+" addressed journal returned another observer")
    return {"run":run,"manifest_sha256":entry["manifest_sha256"],"reporting_owners":manifest["reporting_owners"],
            "row_zero_observer":addr,"selected_journal_last_exact_version":journal["last_exact_version"]}


def check_public_discoveries(audit):
    """Trace named public catalogue examples back to both native observer addresses."""
    derived = audit["fresh_defect_catalogue"]
    run = derived["run"]
    if run != "level202-r7904" or derived["native_manifest_sha256"] != audit["verified_manifests_sha256"][run]:
        raise ValueError("Collider discoveries use a different native preparation")

    def verified(name):
        raw = get(CDN+name)
        receipt = audit["files"][name]
        if len(raw) != receipt["bytes"] or sha256(raw).hexdigest() != receipt["sha256"]:
            raise ValueError("Public collider product differs from its signed receipt: "+name)
        return json.loads(raw)

    products = {kind:verified(derived[kind]["manifest"])
                for kind in ("catalogue","native_wiring","screen_replay","benches")}
    if any(product["release"] != RELEASE or product["run"] != run for product in products.values()):
        raise ValueError("Public instrument products mix preparations")
    catalogue = products["catalogue"]
    base = CDN+derived["catalogue"]["manifest"].rsplit("/",1)[0]+"/"
    if (catalogue["products_base"] != base or products["native_wiring"]["bytes_per_cell"] != 24
            or catalogue["source_hashes"]["registry_sha256"] != derived["native_manifest_sha256"]
            or products["benches"]["registry_sha256"] != derived["native_manifest_sha256"]
            or any(products[kind]["catalogue_sha256"] != derived["catalogue"]["sha256"] for kind in ("screen_replay","benches"))):
        raise ValueError("Public discovery geometry, index or bench references differ")
    native = verified(derived["catalogue"]["independent_audit"])
    for charge in ("-3","0","3"):
        example = native["examples"][charge]
        for addr,row,slot,expected in (
                (example["address"],example["row"],example["slot"],int(charge)),
                (example["partner_address"],example["partner_row"],example["opposite_slot"],-int(charge))):
            raw = struct.unpack("<8b",span(run+"/material/electric.i8",8*row,8))
            measured = document(f"{API}/v3/{run}/observers/{addr}?round=1")
            seams = {s["slot"]:s["outward_change"] for s in measured["electric"]["seams"]}
            if (measured["observer"] != addr or measured["release"] != RELEASE
                    or expected != raw[slot] or seams.get(slot) != expected):
                raise ValueError("Published collider entry disagrees with its two native observers")
    return {"run":run, "counts":native["counts"], "first_endpoint_flux_thirds":native["first_endpoint_flux_thirds"],
            "verified_native_examples":native["examples"], "verified_faces":derived["benches"]["faces"],
            "verified_quiet_encounters":derived["benches"]["encounters"]}


def include_files(products, files):
    for name, receipt in files.items():
        if name in products and any(products[name][field] != receipt[field] for field in ("bytes", "sha256")):
            raise ValueError("Conflicting public download receipts: "+name)
        products[name] = receipt


def check_full_sphere():
    run = "level13"
    summary = document(CDN+run+"/level13-observer0.json")
    all_owners = document(CDN+run+"/all-observers-prefix.json")
    census = summary["complete_graph_census"]
    if (census["owners"] != 1342177280 or all_owners["release"] != RELEASE
            or all_owners["version_one"]["attempted"] != census["owners"]
            or all_owners["version_one"]["new_origin_readings"] != 2*census["enrolled_seams"]):
        raise ValueError("Sphere-wide first comparisons disagree with the enrolled graph")
    for owner in (census["owners"]//2, census["owners"]-1):
        material = span(run+"/material/rows.u8",48*owner,48)
        electric = struct.unpack("<8b",span(run+"/material/electric.i8",8*owner,8))
        row = document(f"{API}/v3/{run}/rows/{owner}?round=2")
        if (row["release"] != RELEASE or row["observer"] != str(owner)
                or row["record"] != decode_record(material,schema={"row_bytes":48},round_cut=2)
                or row["electric"]["initial_charge"] != electric[5]):
            raise ValueError(f"Public full-sphere native byte range or observer differs at {owner}")
    last = summary["last_exact_version"]
    for tick in (1,2,last//2,last):
        obj = document(f"{API}/v3/{run}/journal/{tick}?limit=1")
        if (obj["release"]!=RELEASE or obj["matched_readings"]<1
                or obj["readings"][0]["supplier_version"]!=tick-1):
            raise ValueError("Public central journal differs at version "+str(tick))
    end = document(f"{API}/v3/{run}/journal/{last+1}?limit=1")
    if end["matched_readings"]!=0 or end["seal_version"]!=last+1:
        raise ValueError("Public central journal seal differs")
    return {"owners":census["owners"],"selected_origins":summary["origin_count"],"last_productive_version":last,
            "seal_version":end["seal_version"],"verified_material_range_rows":[0,census["owners"]//2,census["owners"]-1]}


def check_signed_cuts(runs, products, anchor):
    key = load_pem_public_key(anchor)
    receipts = {}
    for run in sorted(name for name in runs if name.startswith("level202-")):
        scope = f"audits/{run}-defect-catalogue/"
        hashes = {}
        for filename in ("discovery.json", "assays/lepton-triple.json"):
            data = get(CDN+scope+filename)
            record = json.loads(data)
            signature = record["signature"]
            if (record["run"] != run or record["release"] != RELEASE
                    or record["native_manifest_sha256"] != runs[run]["manifest_sha256"]
                    or signature["algorithm"] != "Ed25519" or get(CDN+signature["public_key"]) != anchor
                    or any(not name.startswith(scope) for name in record["files"])):
                raise ValueError("Signed discovery uses another run, key or scope: "+run)
            key.verify(get(CDN+signature["path"]), data)
            for reference in record["products"].values():
                if record["files"][reference["path"]]["sha256"] != reference["sha256"]:
                    raise ValueError("Signed product reference differs from its download: "+reference["path"])
            if filename == "discovery.json":
                catalogue_sha = record["products"]["catalogue"]["sha256"]
            elif record["discovery_sha256"] != hashes["discovery.json"] or record["catalogue_sha256"] != catalogue_sha:
                raise ValueError("Signed observer assay differs from its discovery catalogue: "+run)
            hashes[filename] = sha256(data).hexdigest()
            include_files(products, record["files"])
        receipts[run] = hashes
    return receipts


def main():
    directory = document(API+"/v3")
    catalogue = document(CDN+"catalogue.json")
    supplement = document(CDN+"supplementary.json")
    runs = {**catalogue["runs"], **supplement["runs"]}
    if (set(runs)!=EXPECTED or {r["id"] for r in directory["runs"]}!=EXPECTED
            or any(x["release"]!=RELEASE for x in (directory,catalogue,supplement))):
        raise ValueError("Public catalogue does not match the release")
    audit_bytes = get(CDN+"audits.json")
    audit = json.loads(audit_bytes)
    anchor = Path(__file__).with_name("electric-audit-public-key.pem").read_bytes()
    if (audit["release"] != RELEASE or get(CDN+audit["index_signature"]["verification_key"]) != anchor
            or audit["verified_manifests_sha256"] != {name: card["manifest_sha256"] for name, card in runs.items()}):
        raise ValueError("Public audit key or catalogue differs from the independently verified release")
    load_pem_public_key(anchor).verify(get(CDN+audit["index_signature"]["file"]), audit_bytes)
    discoveries = check_public_discoveries(audit)
    source_bytes = get(CDN+"sources.json")
    sources = json.loads(source_bytes)
    source_register = {"manifest":"sources.json", "sha256":sha256(source_bytes).hexdigest(),
                       "native_layout":"source/native-row-schema.json"}
    if (sources["release"] != RELEASE or audit["scientific_source_register"] != source_register
            or source_register["native_layout"] not in sources["sources"]):
        raise ValueError("Scientific replay sources differ from the signed acquisition register")
    for name, spec in sources["sources"].items():
        data = get(CDN+name)
        if len(data) != spec["bytes"] or sha256(data).hexdigest() != spec["sha256"]:
            raise ValueError("Scientific replay source checksum differs: "+name)
    products = dict(audit["files"])
    include_files(products, sources["sources"])
    for run, card in runs.items():
        raw = get(CDN+card["manifest"])
        if sha256(raw).hexdigest() != card["manifest_sha256"]:
            raise ValueError("Download catalogue changed for "+run)
        include_files(products, json.loads(raw)["files"])
    signed_cuts = check_signed_cuts(runs, products, anchor)
    with ThreadPoolExecutor(max_workers=10) as pool:
        download_bytes = sum(pool.map(check_download, sorted(products.items())))
    with ThreadPoolExecutor(max_workers=2) as pool:
        checked = list(pool.map(run_check,sorted(runs.items())))
    full_sphere = check_full_sphere()
    for tick in (0,2,3,1500,3000):
        obj = document(f"{API}/v3/level202-r3000/face-field/{tick}")
        if (obj["release"]!=RELEASE or obj["tick"]!=tick or obj["denominator"]!="9^tick"
                or [int(x,16) for x in obj["outward_numerators_hex"]]!=[-int(x,16) for x in obj["peer_numerators_hex"]]):
            raise ValueError(f"Public face tick {tick} failed")
    print(json.dumps({"release":RELEASE,"runs":checked,"verified_face_ticks":[0,2,3,1500,3000],
                      "verified_audit_sha256":sha256(audit_bytes).hexdigest(),
                      "verified_public_objects":len(products),"verified_public_bytes":download_bytes,
                      "whole_level13_public_access":full_sphere,
                      "verified_signed_slice_registrations":signed_cuts,
                      "verified_defect_catalogue":discoveries,
                      "verified_replay_sources":sources["sources"]},indent=2))


if __name__ == "__main__":
    main()
