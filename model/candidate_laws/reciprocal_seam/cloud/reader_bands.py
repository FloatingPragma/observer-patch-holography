"""Stream a complete selected sphere journal into paginated, compressed version bands."""
import argparse
from collections import OrderedDict
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import zlib

import numpy as np


WIDTH = 256
BLOCK = 8192
LAYOUT = np.dtype([("offset","<u8"),("size","<u4"),("count","<u4")])
SPOOL = np.dtype([("version","<u4"), *LAYOUT.descr])


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def jsonfile(path, value):
    path.write_text(json.dumps(value,separators=(",",":"))+"\n")


def stream(archive, stack, name, dtype, count):
    fp = stack.enter_context(archive.open(name+".npy"))
    version = np.lib.format.read_magic(fp)
    header = { (1,0): np.lib.format.read_array_header_1_0, (2,0): np.lib.format.read_array_header_2_0 }
    shape, fortran, actual = header[version](fp)
    if shape != (count,) or fortran or actual != np.dtype(dtype):
        raise ValueError(f"Invalid measurement array {name}")
    return fp


class Writers:
    """At most eight active band file pairs, regardless of the number of versions."""
    def __init__(self, out, scratch):
        self.out, self.scratch = out, scratch
        self.current = OrderedDict()
        self.sizes = {}

    def append(self, version, count, compressed):
        band = version//WIDTH
        pair = self.current.pop(band,None)
        if pair is None:
            if len(self.current) >= 8:
                obsolete = self.current.popitem(last=False)[1]
                for f in obsolete:
                    f.close()
            stem = f"band-{band:05d}"
            pair = (self.out.joinpath(stem+".bin").open("ab"),self.scratch.joinpath(stem+".spool").open("ab"))
        self.current[band] = pair
        offset = self.sizes.get(band,0)
        pair[0].write(compressed)
        pair[1].write(struct.pack("<IQII",version,offset,len(compressed),count))
        self.sizes[band] = offset+len(compressed)

    def close(self):
        for pair in self.current.values():
            for f in pair:
                f.close()
        self.current.clear()


def block_data(keys, kind):
    delta = np.empty(len(keys),dtype="<u4")
    delta[0] = keys[0]
    np.subtract(keys[1:],keys[:-1],out=delta[1:])
    raw = delta.tobytes()+kind.tobytes()
    compressed = zlib.compress(raw,1)
    recovered = zlib.decompress(compressed)
    if (not np.array_equal(np.cumsum(np.frombuffer(recovered,"<u4",count=len(keys)),dtype="<u4"),keys)
            or recovered[4*len(keys):] != kind.tobytes()):
        raise ValueError("Compressed measurement block differs from its source")
    return compressed


def build(report_path, source, out, batch=4_194_304):
    report = json.loads(report_path.read_text())
    if not report["closure_certified"] or report["observer_native_address"] != "0" or report["key_offset_base"] != "0":
        raise ValueError("This band format targets complete native sphere observer zero")
    if digest(source) != report["journal_file_sha256"]:
        raise ValueError("Selected archive checksum differs from the closure receipt")
    total, depth = report["origin_count"], report["last_exact_version"]
    out.mkdir(parents=True,exist_ok=True)
    if any(out.glob("band-*")):
        raise ValueError("Use an empty destination for a fresh conversion")
    counts = np.zeros(depth+1,dtype="<u8")
    last_key = last_version = 0
    with TemporaryDirectory(prefix="rs-version-bands-",dir=out) as temp, ZipFile(source) as ar, ExitStack() as stack:
        scratch = Path(temp)
        fps = [stream(ar,stack,name,typ,total) for name,typ in
               (("offset_delta","<u8"),("version_delta","<i4"),("port_and_load","u1"))]
        writers = Writers(out,scratch)
        stack.callback(writers.close)
        for start in range(0,total,batch):
            n = min(batch,total-start)
            keys = np.cumsum(np.frombuffer(fps[0].read(8*n),"<u8"),dtype="<u8")
            versions = np.cumsum(np.frombuffer(fps[1].read(4*n),"<i4"),dtype="<i4")
            kinds = np.frombuffer(fps[2].read(n),"u1")
            keys += last_key
            versions += last_version
            if (len(keys)!=n or len(kinds)!=n or len(versions)!=n or versions.min()<0 or versions.max()>depth
                    or keys[-1] >= report["reporting_owners"] or keys[-1] > np.iinfo("u4").max
                    or np.any(keys[1:]<=keys[:-1]) or (start and keys[0]<=last_key)
                    or np.any(kinds%4>2) or np.any(kinds//4>3)
                    or np.any((kinds//4 == 3) != (versions == 0))):
                raise ValueError("Invalid native journal batch")
            if start == 0 and (keys[0] != 0 or versions[0] != 0):
                raise ValueError("Missing local origin")
            last_key, last_version = int(keys[-1]), int(versions[-1])
            order = np.argsort(versions,kind="stable")
            sorted_versions, sorted_keys, sorted_kinds = versions[order], keys[order].astype("<u4"), kinds[order]
            boundaries = np.r_[0,np.flatnonzero(sorted_versions[1:]!=sorted_versions[:-1])+1,n]
            for lo,hi in zip(boundaries[:-1],boundaries[1:],strict=True):
                version = int(sorted_versions[lo])
                counts[version] += hi-lo
                for at in range(lo,hi,BLOCK):
                    end = min(hi,at+BLOCK)
                    framed = block_data(sorted_keys[at:end], sorted_kinds[at:end])
                    writers.append(version,end-at,framed)
            if start//batch % 32 == 0:
                print(f"Indexed {start+n:,} / {total:,} measurements",flush=True)
        if any(fp.read(1) for fp in fps):
            raise ValueError("Columns extend beyond the certified journal")
        writers.close()
        if int(counts.sum()) != total or counts[0] != 1 or np.any(counts == 0):
            raise ValueError("Version coverage mismatch")
        inventory = {}
        for band, size in sorted(writers.sizes.items()):
            stem = f"band-{band:05d}"
            m = np.fromfile(scratch/(stem+".spool"),dtype=SPOOL)
            assert size == (out/(stem+".bin")).stat().st_size
            # SPOOL is in native-address batch order. Stable grouping therefore
            # preserves the original ordering of origins within each version.
            m = m[np.argsort(m["version"],kind="stable")]
            descriptors = np.empty(len(m),dtype=LAYOUT)
            for column in LAYOUT.names:
                descriptors[column] = m[column]
            descriptors.tofile(out/(stem+".idx"))
            first,last = band*WIDTH,min((band+1)*WIDTH,depth+1)
            at = np.searchsorted(m["version"],np.arange(first,last+1))
            assert np.array_equal(np.add.reduceat(m["count"].astype("<u8"),at[:-1]),counts[first:last])
            jsonfile(out/(stem+".json"),{"first":first,"offsets":at.tolist(),"counts":counts[first:last].tolist()})
            for ext in (".idx",".json",".bin"):
                p = out/(stem+ext)
                inventory[p.name] = {"bytes":p.stat().st_size,"sha256":digest(p)}
    info = {"release":report["release"],"observer":report["observer_native_address"],
            "origin_count":total,"last_exact_version":depth,"seal_version":report["seal_version"],
            "supplier_offsets_by_native_slot":report["supplier_offsets_by_native_slot"],
            "source_sha256":report["journal_file_sha256"],"rows_per_band":WIDTH,"maximum_block_entries":BLOCK,
            "files":inventory}
    jsonfile(out/"bands.json",info)
    return info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipt",type=Path)
    p.add_argument("journal",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--batch",type=int,default=4_194_304)
    a = p.parse_args()
    if a.batch < 1:
        p.error("--batch must be positive")
    x = build(a.receipt,a.journal,a.out,a.batch)
    print("Verified complete version index",x["origin_count"],flush=True)
