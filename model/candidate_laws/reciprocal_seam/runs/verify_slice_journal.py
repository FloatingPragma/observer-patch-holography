"""Verify a downloaded selected sphere or slice journal, its full supplier route and an optional nested prefix."""
import argparse
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from ..level202_observer import FIELDS
from .read_selected import packed_blocks


def require(condition, text):
    if not np.all(condition):
        raise ValueError(text)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def check_route(receipt, route):
    require(digest(route)==receipt["route_file_sha256"],"Route digest changed")
    center=int(receipt["observer_native_address"])-int(receipt["key_offset_base"])
    previous=center
    count=0
    with gzip.open(route,"rt") as stream:
        for count,line in enumerate(stream,1):
            owner,version,slot,peer=map(int,line.split())
            require(owner==previous and version==receipt["last_exact_version"]+1-count and 0<=slot<3,
                    "The supplier route skips a journal version")
            previous=peer
        require(count==receipt["last_exact_version"] and previous==receipt["deepest_origin_key_offset"],
                "The supplier route ends at a different origin")
    return count


def check_sphere_prefix(manifest_path, prefix_path, receipt_path, journal, route):
    registry=json.loads(manifest_path.read_bytes())
    receipt=json.loads(receipt_path.read_bytes())
    run=registry["run"]
    require(registry["release"]==receipt["release"] and registry["closure_certified"] and receipt["closure_certified"]
            and registry["owners"]==registry["reporting_owners"]==20*4**receipt["level"]
            and registry["origin_count"]==receipt["origin_count"]
            and registry["last_exact_version"]==receipt["last_exact_version"],"Incorrect whole-sphere registry")
    bound={"all-observers-prefix.json":prefix_path,receipt_path.name:receipt_path,receipt["journal"]:journal,receipt["route"]:route}
    for name,path in bound.items():
        entry=registry["files"].get(run+"/"+name)
        if entry is None:
            raise ValueError("The whole-sphere registry has no "+name)
        actual=digest(path) if path!=journal else receipt["journal_file_sha256"]
        require(path.stat().st_size==entry["bytes"] and actual==entry["sha256"],"Different registered sphere product "+name)
    prefix=json.loads(prefix_path.read_bytes());previous=prefix["owners"]
    require(previous==registry["owners"],"Wrong whole-sphere prefix denominator")
    compared=[]
    for name in ("version_one","version_two"):
        cohort=prefix[name];bins=cohort["counts_by_number_of_arrivals_0_through_6"]
        require(cohort["attempted"]==previous==sum(bins) and cohort["new_seals"]==bins[0] and
                cohort["productive_updates"]==previous-bins[0] and sum(i*n for i,n in enumerate(bins))==
                sum(cohort["counts_by_measured_load"])==cohort["new_origin_readings"],"Incomplete fleet prefix at "+name)
        compared.append(dict(attempted=previous,productive_updates=cohort["productive_updates"],new_seals=bins[0],
                             new_origin_readings=cohort["new_origin_readings"]))
        previous=cohort["productive_updates"]
    return dict(registry_sha256=digest(manifest_path),prefix_sha256=digest(prefix_path),receipt_sha256=digest(receipt_path),
                electric_sha256=registry["electric_sha256"],reporting_owners=registry["reporting_owners"],
                selected_seal_version=receipt["seal_version"],version_one=compared[0],version_two=compared[1])


def verify(receipt_path, journal, route, earlier_path=None):
    receipt=json.loads(receipt_path.read_bytes())
    n=receipt["origin_count"]
    center=int(receipt["observer_native_address"])-int(receipt["key_offset_base"])
    require(journal.stat().st_size==receipt["journal_file_bytes"] and digest(journal)==receipt["journal_file_sha256"],
            "Incorrect downloaded journal length or SHA-256")
    earlier=json.loads(earlier_path.read_bytes()) if earlier_path else None
    if earlier is not None:
        require(all(receipt[k]==earlier[k] for k in ("release","base_seed","observer_native_address","key_offset_base"))
                and earlier["last_exact_version"]<receipt["last_exact_version"],"Earlier receipt describes a different preparation")
    deepest=receipt["deepest_origin_key_offset"]
    seen_deepest=False
    last=receipt["last_exact_version"]
    if receipt["closure_certified"]:
        require(receipt["seal_version"]==last+1 and receipt.get("first_halo_version") is None,
                "A closed journal requires its next-version seal on the complete component")
    else:
        require(receipt.get("seal_version") is None and receipt["first_halo_version"]==last+1,
                "A slice prefix must end immediately before its first halo version")
    version_counts=np.zeros(last+1,dtype=np.int64)
    load_counts=np.zeros(3,dtype=np.int64)
    port_counts=np.zeros(4,dtype=np.int64)
    raw=sha256();prefix=sha256();prefix_count=0
    consumed=0
    for keys,versions,kinds in packed_blocks(journal,n):
        length=len(keys)
        slots,loads=kinds//4,kinds%4
        require((versions>=0)&(versions<=last)&(loads<=2)&(slots<=3),"Outside the registered journal alphabet")
        require((slots==3)==(versions==0),"Invalid local origin")
        require((keys==center)==(versions==0),"A different native origin was recorded at version zero")
        ix=np.flatnonzero(keys==deepest)
        if len(ix):
            j=ix[0]
            require(versions[j]==last and loads[j]==receipt["deepest_origin_load"],"Deepest origin was misidentified")
            seen_deepest=True
        block=np.empty(length,dtype=FIELDS)
        block["key"],block["version"],block["load"],block["port"]=keys,versions,loads,slots
        raw.update(block.tobytes())
        if earlier is not None:
            selected=block[versions<=earlier["last_exact_version"]]
            prefix.update(selected.tobytes());prefix_count+=len(selected)
        version_counts+=np.bincount(versions,minlength=last+1)
        load_counts+=np.bincount(loads,minlength=3)
        port_counts+=np.bincount(slots,minlength=4)
        consumed+=length
    require(np.all(version_counts>0) and version_counts[0]==1 and seen_deepest,"The productive journal is incomplete")
    require(raw.hexdigest()==receipt["raw_origin_rows_sha256"] and load_counts.tolist()==receipt["load_counts"] and
            port_counts.tolist()==receipt["ingress_counts_slots_0_1_2_self"],"Decoded origin digest or census differs")
    if earlier is not None:
        require(prefix_count==earlier["origin_count"] and prefix.hexdigest()==earlier["raw_origin_rows_sha256"],
                "The overlapping earlier journal differs")
    return dict(release=receipt["release"],verifier_sha256=digest(Path(__file__)),packed_reader_sha256=digest(Path(packed_blocks.__code__.co_filename)),
                observer=receipt["observer_native_address"],archive_sha256=digest(journal),
                raw_origin_sha256=raw.hexdigest(),decoded_origins=consumed,productive_versions=last,
                load_counts=load_counts.tolist(),ingress_counts_slots_0_1_2_self=port_counts.tolist(),
                validated_supplier_route_length=check_route(receipt,route),
                first_halo_version=receipt.get("first_halo_version"),closure_certified=receipt["closure_certified"],
                shared_earlier_prefix=({"origins":prefix_count,"through_version":earlier["last_exact_version"],
                    "raw_origin_sha256":prefix.hexdigest(),"earlier_receipt_sha256":digest(earlier_path)} if earlier else None))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipt",type=Path);p.add_argument("journal",type=Path)
    p.add_argument("--route",type=Path);p.add_argument("--earlier",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--sphere-manifest",type=Path);p.add_argument("--sphere-prefix",type=Path)
    a=p.parse_args();route=a.route or a.receipt.parent/json.loads(a.receipt.read_bytes())["route"]
    if bool(a.sphere_manifest)!=bool(a.sphere_prefix):
        p.error("Supply both --sphere-manifest and --sphere-prefix to bind the all-observer survey")
    measured=verify(a.receipt,a.journal,route,a.earlier)
    if a.sphere_manifest:
        measured["registered_whole_sphere"]=check_sphere_prefix(a.sphere_manifest,a.sphere_prefix,a.receipt,a.journal,route)
    report=json.dumps(measured,indent=2)+"\n"
    if a.out:a.out.write_text(report)
    print(report,end="")
