"""Stream and bind every original gateway byte; authenticate the selected original AB files."""
import argparse
from hashlib import sha256
from pathlib import Path
from .common import HERE,archives,frame,result_file


def run(folder):
    manifest,_,fingerprint=archives(folder)
    geom=frame();op=geom["antipodes"]
    names=("invalid","active_lower","active_higher","active_equal","inert_lower","inert_higher")
    lookup=bytearray(256)
    for p in range(12):
        for q in range(12):
            lookup[p+(q<<4)]=(4 if p<q else 5) if q==op[p] else (1 if p<q else 2 if p>q else 3)
    table=bytes(lookup)
    checks={};levels=manifest["levels"]
    for name in [*(f"L{l}.gates" for l in levels),*(f"L{l}.external" for l in (6,12,13))]:
        digest=sha256();total=0;counts=[0]*6; gates=name.endswith(".gates")
        with (folder/name).open("rb") as stream:
            while chunk:=stream.read(8*1024*1024):
                total+=len(chunk);digest.update(chunk)
                if gates:
                    classified=chunk.translate(table)
                    for i in range(6):counts[i]+=classified.count(i)
        got={"bytes":total,"sha256":digest.hexdigest()}
        if got!=manifest["files"][name]:raise ValueError(f"full original hash mismatch at {name}")
        if gates:
            if counts[0] or counts[1]!=counts[2] or counts[4]!=counts[5] or counts[3]%2:
                raise ValueError("full-file label/port census asymmetry")
            got["directed"]=dict(zip(names,counts))
            got["undirected_gateways"]=total//2
            got["undirected_inert"]=counts[4]
        checks[name]=got
        print(name,total,got.get("undirected_inert","signs"),digest.hexdigest(),flush=True)
    return {"schema":"mv-formation-gateway-census-v1","formation_manifest_sha256":fingerprint,
            "frame":geom,"files":checks}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("archive",type=Path)
    parser.add_argument("--write",action="store_true");args=parser.parse_args()
    result_file(HERE/"census.json",run(args.archive),args.write)
