"""Verify a downloaded selected Level 202 journal, its entire supplier route and a nested earlier journal."""
import argparse
from contextlib import ExitStack
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ..level202_observer import FIELDS


def require(condition, text):
    if not np.all(condition):
        raise ValueError(text)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def column(archive, stack, name, dtype, size):
    handle=stack.enter_context(archive.open(name+".npy"))
    version=np.lib.format.read_magic(handle)
    if version==(1,0):
        shape, order, stored=np.lib.format.read_array_header_1_0(handle)
    elif version==(2,0):
        shape, order, stored=np.lib.format.read_array_header_2_0(handle)
    else:
        raise ValueError("Unsupported native NPY header")
    require(shape==(size,) and not order and stored==dtype,"Journal column layout differs for "+name)
    return handle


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
    version_counts=np.zeros(last+1,dtype=np.int64)
    load_counts=np.zeros(3,dtype=np.int64)
    port_counts=np.zeros(4,dtype=np.int64)
    raw=sha256();prefix=sha256();prefix_count=0
    previous_key=0;previous_version=0;consumed=0
    with ZipFile(journal) as archive, ExitStack() as stack:
        dtypes=[np.dtype(x) for x in ("<u8","<i4","u1")]
        streams=[column(archive,stack,name,t,n) for name,t in zip(("offset_delta","version_delta","port_and_load"),dtypes)]
        while consumed<n:
            length=min(262144,n-consumed)
            columns=[np.frombuffer(fp.read(length*t.itemsize),dtype=t) for fp,t in zip(streams,dtypes)]
            require(all(len(c)==length for c in columns),"Truncated journal column")
            offsets,steps,kinds=columns
            require(np.all(offsets[(1 if consumed==0 else 0):]>0),"Native origin offsets repeat")
            keys=np.cumsum(offsets,dtype="<u8")+np.uint64(previous_key)
            require(np.all(keys[1:]>keys[:-1]) and (not consumed or keys[0]>previous_key),"Native origin offsets wrap")
            versions=np.cumsum(steps,dtype=np.int64)+previous_version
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
            previous_key,previous_version=int(keys[-1]),int(versions[-1]);consumed+=length
        require(all(not f.read(1) for f in streams),"Trailing journal data")
    require(np.all(version_counts>0) and version_counts[0]==1 and seen_deepest,"The productive journal is incomplete")
    require(raw.hexdigest()==receipt["raw_origin_rows_sha256"] and load_counts.tolist()==receipt["load_counts"] and
            port_counts.tolist()==receipt["ingress_counts_slots_0_1_2_self"],"Decoded origin digest or census differs")
    if earlier is not None:
        require(prefix_count==earlier["origin_count"] and prefix.hexdigest()==earlier["raw_origin_rows_sha256"],
                "The overlapping earlier journal differs")
    return dict(release=receipt["release"],observer=receipt["observer_native_address"],archive_sha256=digest(journal),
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
    a=p.parse_args();route=a.route or a.receipt.parent/json.loads(a.receipt.read_bytes())["route"]
    report=json.dumps(verify(a.receipt,a.journal,route,a.earlier),indent=2)+"\n"
    if a.out:a.out.write_text(report)
    print(report,end="")
