"""Anonymous read-only archive API. The Lambda fetches only fixed public CDN paths."""
from bisect import bisect_left, bisect_right
from functools import lru_cache
import json
import logging
import re
import struct
import zlib
from urllib.error import HTTPError
from urllib.parse import parse_qs
from urllib.request import Request, urlopen

from coupled_decode import decode_record


RELEASE = "20261201-versioned-v3"
CDN = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"+RELEASE+"/observations/"
API = "https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3"
SMALL = {f"level{i}":20*4**i for i in range(1,5)}
SELECTED = {"level8": "supplementary/level8/level8-observer0.json",
            "level10": "level10/level10-observer0.json",
            "level202-r2582": "supplementary/level202-r2582/level202-central.json",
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


def coverage(run):
    base = API+"/"+run
    result = {"release":RELEASE,"id":run,"index":CDN+"catalogue.json"}
    if run in SMALL:
        result.update(owners=SMALL[run],scope="Complete native material and versioned histories through the seal for every observer.",
                      download=CDN+f"supplementary/small-spheres/{run}-seed2026120113.npz",
                      material=base+"/observers/{native_address}?round=2",
                      journal=base+"/observers/{native_address}/journal/{version}?offset=0&limit=50")
        return result
    info = metadata(SELECTED[run])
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
        archive = SELECTED[run].rsplit("/",1)[0]+"/"+report["journal"]
    result.update(reporting_owners=count, observer=str(receiver), origin_count=report["origin_count"],
                  last_exact_version=report["last_exact_version"], seal_version=report["last_exact_version"]+1 if closure else None,
                  scope="Complete selected observer history" if closure else "Certified selected observer prefix up to the first reachable halo",
                  receipt=CDN+SELECTED[run],download=CDN+archive)
    if run in {"level10", "level202-r3000", "level15-patch"}:
        result.update(material=base+"/observers/{native_address}?round=2",
                      material_by_reporting_ordinal=base+"/rows/{reporting_ordinal}?round=2")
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


def material(run, key, ordinal, cut):
    if run in SMALL or run == "level10":
        n = SMALL[run] if run in SMALL else 20*4**10
        if key >= n:
            raise Absent("Observer outside the complete sphere")
        addr = index = key
        root = f"api/{run}/" if run in SMALL else "supplementary/level10/material/"
    elif run in {"level15-patch","level202-r3000"}:
        root = f"api/{run}/" if run == "level15-patch" else "supplementary/level202-r3000/material/"
        info = metadata(f"api/{run}/material-index.json")
        base = int(info["key_offset_base"])
        if ordinal:
            if key >= info["reporting"]:
                raise Absent("Ordinal outside the reporting core")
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
    else:
        raise Unsupported("Per-observer material cuts are outside this API dataset's coverage")
    data = fetch(root+"rows.u8",48*index,48)
    return {"release":RELEASE,"run":run,"observer":str(addr),"instrument":"Native material comparison at cuts 0–2",
            "record":decode_record(data,schema={"row_bytes":48},round_cut=cut)}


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
        peers = struct.unpack("<III",fetch(root+"neighbors.u32",12*owner,12))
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
            return answer(200,{"release":RELEASE,"runs":[{"id":r,"coverage":API+"/"+r} for r in RUNS],
                               "catalogue":CDN+"catalogue.json"})
        if run not in RUNS:
            raise Absent("Unknown archived run")
        if route == "GET /v3/{run}":
            if q:
                raise ValueError("This route has no query parameters")
            return answer(200,coverage(run))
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
