"""Anonymous read-only archive API. The Lambda fetches only fixed public CDN paths."""
from bisect import bisect_left, bisect_right
from functools import lru_cache
import json
import hashlib
from pathlib import Path
import logging
import re
import struct
import zlib
from urllib.error import HTTPError
from urllib.parse import parse_qs
from urllib.request import Request, urlopen

from coupled_decode import decode_record


RELEASE = "20261203-electric-seams-v1"
CDN = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"+RELEASE+"/observations/"
API = "https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3"
SMALL = {f"level{i}":20*4**i for i in range(1,5)}
SELECTED = {"level8": "level8/level8-observer0.json",
            "level10": "level10/level10-observer0.json",
            "level202-r2582": "level202-r2582/level202-central.json",
            "level202-r3000": "level202-r3000/level202-central.json",
            "level15-patch": "level15-patch/level15.json",
            "level13": "level13/level13-observer0.json"}
RUNS = tuple(SMALL) + tuple(SELECTED)


class Absent(Exception):
    pass


class Unsupported(Exception):
    pass


def number(text):
    if not re.fullmatch(r"0|[1-9][0-9]{0,124}", str(text)):
        raise ValueError("Use a nonnegative decimal integer")
    return int(text)


def fetch(path, begin=None, length=None):
    headers = {"User-Agent":"OPH-v3-observer-reader/1"}
    if begin is not None:
        headers["Range"] = f"bytes={begin}-{begin+length-1}"
    with urlopen(Request(CDN+path,headers=headers),timeout=8) as response:
        if begin is not None:
            expected = f"bytes {begin}-{begin+length-1}/"
            if response.status != 206 or not response.headers.get("Content-Range","").startswith(expected):
                raise RuntimeError("CDN did not return the requested archive range")
            result = response.read(length+1)
            if len(result) != length:
                raise RuntimeError("Truncated archive range")
        else:
            result = response.read(2_000_001)
            if len(result) > 2_000_000:
                raise RuntimeError("Unexpected response size for archive metadata")
    return result


@lru_cache(maxsize=32)
def metadata(path):
    return json.loads(fetch(path))


def level13_index():
    try:
        return metadata("api/level13/bands.json")
    except HTTPError as error:
        if error.code in (403,404):
            return None
        raise


FULL = {**SMALL, **{f"level{i}": 20 * 4**i for i in (8, 10, 13)}}
FIELD_RUN = "level202-r3000"


def larger_runs():
    try:
        register = metadata("supplementary.json")
    except HTTPError as error:
        if error.code in (403, 404):
            return {}
        raise
    if register["release"] != RELEASE:
        raise RuntimeError("Supplementary catalogue belongs to another release")
    for key, entry in register["runs"].items():
        if (not re.fullmatch(r"level202-r[1-9][0-9]{3,5}", key) or key in RUNS
                or entry["manifest"] != key+"/manifest.json"
                or not re.fullmatch("[0-9a-f]{64}", entry["manifest_sha256"])):
            raise RuntimeError("Unregistered supplementary path")
    return register["runs"]


def coverage(run):
    base = API+"/"+run
    result = {"release": RELEASE, "id": run, "index": CDN+"catalogue.json",
              "catalogue": CDN+run+"/manifest.json", "electric_receipt": CDN+run+"/material/electric-summary.json",
              "electric_download": CDN+run+"/material/electric.i8",
              "material": base+"/observers/{native_address}?round=2",
              "material_by_reporting_ordinal": base+"/rows/{reporting_ordinal}?round=2"}
    if run == FIELD_RUN:
        result.update(face_field_manifest=CDN+run+"/face-field/manifest.json",
                      face_field=base+"/face-field/{tick}")
    if run in SMALL:
        result.update(owners=SMALL[run],scope="Complete native material and versioned histories through the seal for every observer.",
                      download=CDN+f"{run}/{run}-seed2026120113.npz",
                      material=base+"/observers/{native_address}?round=2",
                      journal=base+"/observers/{native_address}/journal/{version}?offset=0&limit=50")
        return result
    selected_path = SELECTED.get(run, run+"/level202-central.json")
    info = metadata(selected_path)
    if run == "level15-patch":
        top = info["counts"][-1]
        report = top["central_prefix"]
        count, receiver = top["reporting_owners"], info["native_address"]
        closure = report["first_halo_version"] is None
        archive = "level15-patch/level15-journal.npz"
    else:
        report = info
        count, receiver = report["reporting_owners"], report["observer_native_address"]
        closure = report["closure_certified"]
        archive = selected_path.rsplit("/",1)[0]+"/"+report["journal"]
    result.update(reporting_owners=count, observer=str(receiver), origin_count=report["origin_count"],
                  last_exact_version=report["last_exact_version"], seal_version=report["last_exact_version"]+1 if closure else None,
                  scope="Complete selected observer history" if closure else "Certified selected observer prefix up to the first reachable halo",
                  receipt=CDN+selected_path,download=CDN+archive)
    if run == "level13":
        result["catalogue"] = CDN+"level13/manifest.json"
        result["journal"] = base+"/journal/{version}"
        bands = level13_index()
        if bands and bands["source_sha256"] != info["journal_file_sha256"]:
            raise RuntimeError("Selected version index refers to a different archive")
        result["journal_api_scope"] = ("Every selected-observer version, in pages of 1 to 128 readings"
                                       if bands else "Directly executed productive versions 1 and 2. The download contains the entire selected history.")
        result["all_observers_prefix"] = CDN+"level13/all-observers-prefix.json"
    else:
        result["journal"] = base+"/journal/{version}?offset=0&limit=50"
    return result


def reporting_rank(run, info, index, page):
    """Map a core storage index to its reporting ordinal on either index encoding."""
    first = page * info["owners_per_page"]
    if "reporting_before_page" in info:
        mask = fetch(run+"/material/core-mask.u8", first, index-first+1)
        return info["reporting_before_page"][page] + sum(mask[:-1])
    path = f"api/{run}/reporting-indices.u32"
    width = info["owners_per_page"]
    low, high = 0, (info["reporting"]-1)//width
    while low < high:
        mid = (low+high+1)//2
        value, = struct.unpack("<I", fetch(path, 4*width*mid, 4))
        if value <= index:
            low = mid
        else:
            high = mid-1
    start = low*width
    size = min(width, info["reporting"]-start)
    chunk = struct.unpack("<"+"I"*size, fetch(path, 4*start, 4*size))
    at = bisect_left(chunk, index)
    if at >= size or chunk[at] != index:
        raise RuntimeError("Material and reporting ordinal indexes disagree")
    return start+at


def material(run, key, ordinal, cut, legacy_id=None):
    root = f"{run}/material/"
    if run in FULL:
        n = FULL[run]
        if key >= n:
            raise Absent("Observer outside the complete sphere")
        addr = index = key
        row = key
    elif run == "level15-patch" or run.startswith("level202-r"):
        info = metadata(f"api/{run}/material-index.json")
        base = int(info["key_offset_base"])
        if ordinal:
            if key >= info["reporting"]:
                raise Absent("Ordinal outside the reporting core")
            row = key
            index, = struct.unpack("<I", fetch(f"api/{run}/reporting-indices.u32",4*key,4))
            addr = base + struct.unpack("<Q",fetch(root+"keys.u64",8*index,8))[0]
        else:
            local = key-base
            page = bisect_right(info["first_keys_by_page"],local)-1
            if page < 0:
                raise Absent("Native address outside this slice")
            first = page * info["owners_per_page"]
            count = min(info["owners_per_page"],info["owners"]-first)
            keys = struct.unpack("<"+"Q"*count,fetch(root+"keys.u64",first*8,count*8))
            at = bisect_left(keys,local)
            if at >= count or keys[at] != local:
                raise Absent("Native address outside this slice")
            addr, index = key, first+at
            if fetch(root+"core-mask.u8",index,1) != b"\x01":
                raise Absent("Observer lies in the simulation halo")
            if legacy_id:
                row = reporting_rank(run, info, index, page)
    else:
        raise Unsupported("Per-observer material cuts are outside this API dataset's coverage")
    data = fetch(root+"rows.u8",48*index,48)
    flux = struct.unpack("<8b", fetch(root+"electric.i8", 8*index, 8))
    electric = {"unit": "e/3", "cohort": "sharp electric comparison on a matched preparation",
                "reference": "change from the prepared seam flux", "initial_charge": flux[5]}
    if cut >= 1:
        neighbors = struct.unpack("<3I", fetch(root+"neighbors.u32", 12*index, 12))
        reverse = tuple(fetch(root+"reverse.u8", 3*index, 3))
        electric["primary_charge"] = flux[6]
        electric["seams"] = []
        for slot, outward in enumerate(flux[:3]):
            if outward == -128:
                continue
            peer = neighbors[slot]
            if run not in FULL:
                peer = base + struct.unpack("<Q", fetch(root+"keys.u64", 8*peer, 8))[0]
            electric["seams"].append({"slot": slot, "peer": str(peer), "peer_slot": reverse[slot],
                                      "outward_change": outward})
    if cut == 2:
        electric["idle_exchange_and_return"] = None if flux[7] == -128 else {
            "slot": flux[7], "outward_after_exchange": flux[3], "outward_after_return": flux[4]}
    if legacy_id:
        peers = struct.unpack("<3I", fetch(root+"neighbors.u32",12*index,12))
        reverse_slots = fetch(root+"reverse.u8",3*index,3)
        ports = fetch(root+"ports.u8",3*index,3)
        gateways = []
        for slot, peer in enumerate(peers):
            peer_addr = peer if run in FULL else base + struct.unpack("<Q",fetch(root+"keys.u64",8*peer,8))[0]
            peer_port = fetch(root+"ports.u8",3*peer+reverse_slots[slot],1)[0]
            gateways.append({"owner":str(peer_addr),"local_port":ports[slot],"peer_port":peer_port})
        return {"schema":"oph.reciprocal-seam.coupled.observer-record.v2","law":"Reciprocal Seam",
                "release":RELEASE,"run":legacy_id,"owner":str(addr),"row":row,"cut":cut,"gateways":gateways,
                "record":decode_record(data,schema={"row_bytes":48},round_cut=cut),"electric":electric}
    return {"release": RELEASE, "run": run, "observer": str(addr),
            "instrument": "Native material and separately prepared electric comparisons",
            "record": decode_record(data, schema={"row_bytes":48}, round_cut=cut), "electric": electric}


def legacy_coverage(run, alias):
    manifest = metadata(run+"/manifest.json")
    geometry = metadata(run+"/material/geometry.json")
    source = metadata("sources.json")["scientific_files_sha256"]
    folder = "rer/model/candidate_laws/reciprocal_seam/cloud/"
    schema_bytes = Path(__file__).with_name("row_schema.json").read_bytes()
    schema = json.loads(schema_bytes)
    names = ("geometry.json","summary.json","electric-summary.json","boundary.json","base_provenance.json")
    digests = {n: manifest["files"][run+"/material/"+n]["sha256"] for n in names if run+"/material/"+n in manifest["files"]}
    digests["row-schema.json"] = hashlib.sha256(schema_bytes).hexdigest()
    samples = ["0"] if run in FULL else [material(run, 0, True, 0)["observer"]]
    provenance = {"release":RELEASE, "seed":manifest["seed"], "geometry_digest":geometry["geometry_digest"],
                  "metadata_sha256":digests, "source_path":CDN+"source/native-scientific-source.tar.gz",
                  "archive_writer_sha256":source[folder+"electric_campaign.py"],
                  "packer_sha256":source[folder+"electric_storage.py"], "scope":schema["scope"],
                  "native_kernel_sha256":manifest["native_kernel_sha256"], "electric_sha256":manifest["electric_sha256"]}
    return {"schema":"oph.reciprocal-seam.coupled.observer-archive.v2", "release":RELEASE,
            "law":"Reciprocal Seam", "run":alias, "level":13 if alias=="level13" else 202,
            "owners":manifest["reporting_owners"], "computed_owners":manifest["owners"], "maximum_cut":2,
            "sample_owners":samples, "provenance":provenance,"row_schema":schema,
            "manifest":CDN+run+"/manifest.json", "electric_receipt":CDN+run+"/material/electric-summary.json"}


def face_tick(run, tick):
    if run != FIELD_RUN:
        raise Unsupported("The separate face-field instrument is registered on the radius-3000 Level 202 run")
    root = run+"/face-field/"
    manifest = metadata(root+"manifest.json")
    if tick > manifest["ticks"]:
        raise Absent("Face tick beyond the recorded field experiment")
    lo, hi = struct.unpack("<2Q", fetch(root+"offsets.u64", 8*tick, 16))
    if not 0 < hi-lo <= 131072 or hi > manifest["files"]["ticks.ndjson"]["bytes"]:
        raise RuntimeError("Invalid archived face-tick byte range")
    fields = json.loads(fetch(root+"ticks.ndjson", lo, hi-lo))
    if fields["tick"] != tick:
        raise RuntimeError("Indexed face tick disagrees with the recorded tick")
    base = int(manifest["key_offset_base"])
    return {"release": RELEASE, "run": run, "clock": "source-free face step",
            "step": manifest["field_step"], "unit": manifest["unit"],
            "denominator": manifest["denominator"], "manifest": CDN+root+"manifest.json",
            "oriented_receiver_pairs": [[str(base+int(a)), str(base+int(b))]
                                        for a,b in manifest["receivers_by_offset"]], **fields}


def record(origin, value, slot, version, peers, base):
    return {"origin":str(origin),"observed_sharp_load":value,"native_slot":slot if version else None,
            "supplier_version":version-1 if version else None,
            "supplier_owner":str(base+peers[slot]) if version else None}


def from_band(root, index, version, offset, limit):
    if version == index["seal_version"]:
        return 0, []
    if version > index["last_exact_version"]:
        raise Absent("Version beyond the local seal")
    stem = root+f"band-{version//index['rows_per_band']:05d}"
    group = metadata(stem+".json")
    local = version-group["first"]
    total = group["counts"][local]
    if offset >= total:
        return total,[]
    lo,hi = group["offsets"][local:local+2]
    descriptors = struct.iter_unpack("<QII",fetch(stem+".idx",16*lo,16*(hi-lo)))
    skip,left = offset,min(limit,total-offset)
    readings = []
    for byte, size, count in descriptors:
        if skip >= count:
            skip -= count
            continue
        if count > index["maximum_block_entries"] or size > 8*count+128:
            raise RuntimeError("Invalid archive block dimensions")
        raw = zlib.decompress(fetch(stem+".bin",byte,size))
        if len(raw)!=5*count:
            raise RuntimeError("Invalid compressed measurement block")
        take = min(left,count-skip)
        origin = 0
        for pos,(delta,) in enumerate(struct.iter_unpack("<I",raw[:4*count])):
            origin += delta
            if skip <= pos < skip+take:
                slot,value = divmod(raw[4*count+pos],4)
                readings.append(record(origin,value,slot,version,index["supplier_offsets_by_native_slot"],0))
            if pos+1 == skip+take:
                break
        left -= take
        if not left:
            break
        skip = 0
    if left:
        raise RuntimeError("Incomplete page of certified measurements")
    return total, readings


def journal(run, owner, version, offset, limit):
    if run in SMALL:
        n = SMALL[run]
        owner = 0 if owner is None else owner
        if owner >= n:
            raise Absent("Observer outside the sphere")
        root = f"api/{run}/"
        vals = [v[0] for v in struct.iter_unpack("<H",fetch(root+"first-receipts.u16",2*n*owner,2*n))]
        latest = max(v>>4 for v in vals if v != 65535)
        seal = latest+1
        if version > seal:
            raise Absent("Version beyond the local seal")
        peers = struct.unpack("<III",fetch(f"{run}/material/neighbors.u32",12*owner,12))
        hits = [(o,v) for o,v in enumerate(vals) if v != 65535 and v>>4 == version]
        readings = [record(o,(v>>2)&3,v&3,version,peers,0) for o,v in hits[offset:offset+limit]]
        total = len(hits)
    elif run == "level13":
        summary = coverage(run)
        if owner not in (None, int(summary["observer"])):
            raise Unsupported("Only observer 0 has an archived complete journal")
        owner = int(summary["observer"])
        seal = summary["seal_version"]
        latest = summary["last_exact_version"]
        bands = level13_index()
        if bands:
            total,readings = from_band("api/level13/",bands,version,offset,limit)
        else:
            if version > seal:
                raise Absent("Version beyond the local seal")
            if version == seal:
                total,readings = 0,[]
            elif version not in (1,2):
                raise Unsupported("Use the complete downloadable journal while the full version index is being verified")
            else:
                info = metadata(SELECTED[run])
                peers = info["supplier_offsets_by_native_slot"]
                lines = fetch("level13/observer0-prefix.txt").decode("ascii").splitlines()
                for line in lines:
                    a,r,size,*words = map(int,line.split())
                    if a == owner and r == version:
                        if len(words) != 3*size:
                            raise RuntimeError("Invalid native prefix row")
                        found = sorted(zip(words[::3],words[1::3],words[2::3]))
                        break
                else:
                    raise RuntimeError("Missing direct prefix version")
                total = len(found)
                readings = [record(o,v,s,version,peers,0) for o,v,s in found[offset:offset+limit]]
    else:
        root = f"api/{run}/"
        info = metadata(root+"versions.json")
        if owner not in (None,int(info["observer"])):
            raise Unsupported("This archive certifies its selected observer only")
        owner = int(info["observer"])
        seal,latest = info["seal_version"],info["last_exact_version"]
        if version > latest and version != seal:
            raise Absent("Version beyond the certified history")
        spans = info["offsets"]
        total = 0 if version == seal else spans[version+1]-spans[version]
        count = min(limit,max(0,total-offset))
        readings = []
        if count:
            raw = fetch(root+"version-entries.bin",9*(spans[version]+offset),9*count)
            base, peers = int(info["key_offset_base"]),info["supplier_offsets_by_native_slot"]
            for key,kind in struct.iter_unpack("<QB",raw):
                slot,value = divmod(kind,4)
                readings.append(record(base+key,value,slot,version,peers,base))
    return {"release":RELEASE,"run":run,"observer":str(owner),"version":version,
            "last_exact_version":latest,"seal_version":seal,"matched_readings":total,"offset":offset,
            "returned_readings":len(readings),"readings":readings,
            "next_offset":offset+len(readings) if offset+len(readings)<total else None}


def answer(status,data):
    return {"statusCode":status,"headers":{"content-type":"application/json","access-control-allow-origin":"*",
            "x-content-type-options":"nosniff","cache-control":"public,max-age=120" if status==200 else "no-store"},
            "body":json.dumps(data,separators=(",",":"))}


def handler(event, context):
    if event.get("requestContext",{}).get("http",{}).get("method") != "GET":
        return answer(405,{"error":"Use GET"})
    args = event.get("pathParameters") or {}
    route,run = event.get("routeKey",""),args.get("run")
    try:
        q = parse_qs(event.get("rawQueryString") or "",keep_blank_values=True,strict_parsing=True,max_num_fields=2)
        if any(len(v) != 1 for v in q.values()):
            raise ValueError("Supply each parameter once")
        if route == "GET /v3":
            if q:
                raise ValueError("This route has no query parameters")
            extras = larger_runs()
            return answer(200,{"release":RELEASE,"runs":[{"id":r,"coverage":API+"/"+r} for r in (*RUNS,*extras)],
                               "catalogue":CDN+"catalogue.json","supplementary_catalogue":CDN+"supplementary.json"})
        if route.startswith("GET /v2/"):
            alias = run
            run = {"level202":"level202-r2582","level13":"level13"}.get(alias)
            if run is None:
                raise Absent("Unknown archived run")
            if route == "GET /v2/{run}":
                if q:
                    raise ValueError("This route has no query parameters")
                return answer(200,legacy_coverage(run, alias))
            if set(q)-{"round"} or route not in ("GET /v2/{run}/rows/{id}","GET /v2/{run}/observers/{id}"):
                raise ValueError("Use a native observer or reporting ordinal and the material round")
            cut = number(q.get("round",["2"])[0])
            if cut > 2:
                raise ValueError("Available material cuts are 0, 1 and 2")
            return answer(200, material(run, number(args["id"]), "/rows/" in route, cut, alias))
        if run not in RUNS and (not re.fullmatch(r"level202-r[1-9][0-9]{3,5}", run or "") or run not in larger_runs()):
            raise Absent("Unknown archived run")
        if route == "GET /v3/{run}":
            if q:
                raise ValueError("This route has no query parameters")
            return answer(200,coverage(run))
        if route == "GET /v3/{run}/face-field/{tick}":
            if q:
                raise ValueError("This route takes a face tick only")
            return answer(200, face_tick(run, number(args["tick"])))
        if route in ("GET /v3/{run}/rows/{id}", "GET /v3/{run}/observers/{id}"):
            if set(q)-{"round"}:
                raise ValueError("Only the material round parameter is supported")
            cut = number(q.get("round",["2"])[0])
            if cut>2:
                raise ValueError("Available material cuts are 0, 1 and 2")
            return answer(200,material(run,number(args["id"]),"/rows/" in route,cut))
        if route in ("GET /v3/{run}/journal/{version}", "GET /v3/{run}/observers/{id}/journal/{version}"):
            if set(q)-{"offset","limit"}:
                raise ValueError("Use offset and limit for journal entries")
            limit = number(q.get("limit",["50"])[0])
            if not 1 <= limit <= 128:
                raise ValueError("limit must be between 1 and 128")
            data = journal(run,number(args["id"]) if "id" in args else None,number(args["version"]),
                           number(q.get("offset",["0"])[0]),limit)
            return answer(200,data)
        raise Absent("Unknown route")
    except Absent as e:
        return answer(404,{"error":str(e)})
    except Unsupported as e:
        return answer(422,{"error":str(e)})
    except ValueError as e:
        return answer(400,{"error":str(e)})
    except HTTPError as e:
        logging.warning("Archive HTTP status %s",e.code)
        return answer(503,{"error":"Archived result is not currently available"})
    except Exception:
        logging.exception("V3 archive request failed")
        return answer(503,{"error":"Archive read failed"})
