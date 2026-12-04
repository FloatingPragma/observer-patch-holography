"""Reopen one seam to a missed origin on the same small-sphere carrier."""
import argparse
from collections import deque
from functools import cache
from hashlib import sha256
import json
import mmap
from pathlib import Path
import struct
from zipfile import ZipFile
from contextlib import ExitStack

import numpy as np
from .three_level_frontier import MANIFESTS, RELEASE, DEFAULT_ARCHIVE

HERE = Path(__file__).resolve().parent
LIMIT = 40


def require(ok, issue):
    if not ok:
        raise ValueError(issue)


def filehash(path):
    with path.open("rb") as stream:
        return sha256_stream(stream)


def sha256_stream(stream):
    obj = sha256()
    for data in iter(lambda: stream.read(1 << 20), b""):
        obj.update(data)
    return obj.hexdigest()


def selected_origins(journal, want, n):
    """Read the checksum-validated complete journal in small batches."""
    owners, versions = [], []
    with ZipFile(journal) as z:
        with z.open("offset_delta.npy") as a, z.open("version_delta.npy") as b:
            for stream,dtype in ((a,"<u8"),(b,"<i4")):
                require(np.lib.format.read_magic(stream)==(1,0),"Unexpected journal array")
                shape, fortran, kind = np.lib.format.read_array_header_1_0(stream)
                require(shape==(n,) and not fortran and kind==np.dtype(dtype),"Unexpected journal dimensions")
            order = np.array(sorted(want),dtype="<u8")
            first, second = 0, 0
            head = 0
            for j in range(0,n,65536):
                width = min(65536,n-j)
                x = np.cumsum(np.frombuffer(a.read(8*width),dtype="<u8"),dtype=np.uint64) + np.uint64(first)
                y = np.cumsum(np.frombuffer(b.read(4*width),dtype="<i4"),dtype=np.int64) + second
                require(len(x)==len(y)==width, "Truncated journal")
                tail = np.searchsorted(order,x[-1],side="right")
                seek = order[head:tail]
                i = np.searchsorted(x,seek)
                actual = x[i]==seek
                owners.extend(map(int,seek[actual]))
                versions.extend(map(int,y[i[actual]]))
                head, first, second = tail, int(x[-1]), int(y[-1])
    return dict(zip(owners,versions,strict=True))


def run(archive,level):
    run = f"level{level}"
    root = archive/run
    manifest = (root/"manifest.json").read_bytes()
    require(sha256(manifest).hexdigest()==MANIFESTS[level],"Different manifest")
    m = json.loads(manifest)
    require(m["release"]==RELEASE and m["closure_certified"],"Wrong release or incomplete receiver")
    record = root/Path(m["receipt"]).name
    require(filehash(record)==m["files"][m["receipt"]]["sha256"],"Changed receiver receipt")
    rec = json.loads(record.read_bytes())
    require(rec["closure_certified"] and int(rec["observer_native_address"])==0 and int(rec["key_offset_base"])==0,
            "Wrong receiver")
    journalspec = m["files"][run+"/"+rec["journal"]]
    journal = root/rec["journal"]
    require(filehash(journal)==journalspec["sha256"],"Changed sealed journal")
    n = m["owners"]
    with ExitStack() as stack:
        fs = {}
        widths = {"neighbors.u32":12,"reverse.u8":3,"rows.u8":48}
        for f,w in widths.items():
            path = root/"material"/f
            require(path.stat().st_size==n*w,"Wrong material length")
            fd = stack.enter_context(path.open("rb")).fileno()
            fs[f] = stack.enter_context(mmap.mmap(fd,0,access=mmap.ACCESS_READ))
        sampled = {}

        @cache
        def recs(actor):
            require(0 <= actor < n,"Unknown actor")
            nbs = struct.unpack_from("<3I",fs["neighbors.u32"],12*actor)
            back = fs["reverse.u8"][3*actor:3*actor+3]
            row = fs["rows.u8"][48*actor:48*(actor+1)]
            require(len(set(nbs))==3 and row[47]==1,"Incomplete native row")
            sampled[actor] = struct.pack("<4I",actor,*nbs)+back+row
            return nbs,back,row

        @cache
        def ports(actor):
            peers,back,row = recs(actor)
            out={}
            for slot,(peer,rev) in enumerate(zip(peers,back,strict=True)):
                p,b,r = recs(peer)
                require(rev <3 and p[rev]==actor and b[rev]==slot,"Bad reciprocal port")
                booked = bool((row[7]>>slot)&(r[7]>>rev)&1)
                out[peer] = (booked,slot,rev,row[4+slot],r[4+rev])
            return out

        def outward(home,max_depth,gate=None):
            dist={home:0}
            parent={home:None}
            todo=deque([home])
            while todo:
                a=todo.popleft()
                if dist[a]==max_depth:
                    continue
                for b,g in sorted(ports(a).items()):
                    if b in dist:
                        continue
                    if g[0] or (gate and {a,b}==set(gate)):
                        dist[b],parent[b]=dist[a]+1,a
                        todo.append(b)
            return dist,parent

        d0,p0=outward(0,LIMIT)
        # Choose the first reachable gateway by original path length and
        # address, and one completely isolated owner on its physical rim.
        pick=None
        for a in sorted(d0,key=lambda x:(d0[x],x)):
            if d0[a]>=LIMIT:
                continue
            for b,p in sorted(ports(a).items()):
                if not p[0] and p[3]>>4 == p[4]>>4 == 3 and all(not x[0] for x in ports(b).values()):
                    pick=(a,b)
                    break
            if pick:
                break
        require(pick is not None,"No bounded gate on this sphere")
        station,tag=pick
        route=[station]
        while route[-1]:
            route.append(p0[route[-1]])
        predicted=d0[station]+1
        initial = selected_origins(journal,set(route)|{tag},rec["origin_count"])
        require(tag not in initial and all(initial[a]==d0[a] for a in route),"Original seal differs")
        active,parents = outward(0,predicted+1,gate=pick)
        require(active[tag]==predicted and parents[tag]==station and tag not in d0,"Gate did not isolate the held tag")
        # Independent synchronous copies of one identified mark on the bounded
        # receiver domain. Other archived links are unchanged.
        def copies(gate):
            holders={tag}
            trace=[]
            for tick in range(1,predicted+2):
                pending={b for a in holders if a in active for b,r in ports(a).items()
                         if b in active and (r[0] or gate and {a,b}==set(gate))}
                fresh=pending-holders
                suppliers={b:min(a for a in holders if b in ports(a) and (ports(a)[b][0] or
                              gate and {a,b}==set(gate))) for b in fresh if b in route}
                holders.update(fresh)
                trace.append({"appointment":tick,"new_receipts_on_certified_route":suppliers})
            return trace
        opened,closed=copies(pick),copies(None)
        require(all(not e["new_receipts_on_certified_route"] for e in closed),"Closed gate leaked")
        seen={int(a):q["appointment"] for q in opened for a in q["new_receipts_on_certified_route"]}
        require(seen=={a:i for i,a in enumerate(route,1)},"Held receiving appointments differ from prediction")
        return {"release":RELEASE,"level":level,"receiver":0,"manifest_sha256":MANIFESTS[level],
                "sealed_journal_sha256":journalspec["sha256"],"native_closed_origin_count":rec["origin_count"],
                "last_exact_local_version_of_original_receiver_history":rec["last_exact_version"],
                "owners_not_in_original_receiver_history":n-rec["origin_count"],
                "unchanged_candidate_gate_geometry":[station,tag],"original_port_receipts":ports(station)[tag],
                "isolated_tag_original_load":recs(tag)[2][0],"original_route_arrivals":initial,
                "tag_first_arrival_predicted_and_read_after_one_booked_gate":predicted,
                "tag_to_receiver_route":[tag,*route],"commissioned_open_receipts":opened,"closed_control_receipts":closed,
                "tested_material_sha256":sha256(b"".join(v for _,v in sorted(sampled.items()))).hexdigest(),
                "readout_unit":"local replay appointment, not a proper time"}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive",type=Path,default=DEFAULT_ARCHIVE)
    cli.add_argument("--verify",action="store_true")
    args=cli.parse_args()
    saved=json.dumps([run(args.archive,l) for l in (8,10)],indent=2)+"\n"
    if args.verify:
        require(saved==(HERE/"gated-tag.json").read_text(),"Changed gate replay")
        print("Verified both sealed journals and the held arrival through exactly one local gate on Levels 8 and 10.")
    else:
        print(saved,end="")
