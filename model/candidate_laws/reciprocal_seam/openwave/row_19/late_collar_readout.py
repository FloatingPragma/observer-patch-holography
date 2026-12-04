"""Separate observed first-origin receipts from a later verified collar record."""
import argparse
from collections import deque
from contextlib import ExitStack
from functools import cache
from hashlib import sha256
import json
import mmap
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")
RELEASE = "20261203-electric-seams-v1"
MANIFESTS = {
    "level202-r3000":"4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904":"c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
HOME = 1597151118
STOP = 57


def require(ok, error):
    if not ok:
        raise ValueError(error)


def digest(raw):
    return sha256(raw).hexdigest()


def fixture():
    base = json.loads((HERE/"two-collar-source.json").read_bytes())
    hold = json.loads((HERE/"cofacial-work.json").read_bytes())
    require(base["runManifestSha256"]==hold["archiveManifestSha256"]==MANIFESTS["level202-r3000"],"Wrong source manifest")
    # The held fixture was picked for the earlier independently replayed
    # electrical circuit, not its arrival spacing.
    return {"ordinary":[[g["a"],g["b"]] for g in base["sourceGateways"]],
            "held":[hold["seamsInOrder"][i] for i in (0,2)]}


def acquire(archive,run,sources):
    root = archive/run
    heard = set(sum((pair for bank in sources.values() for pair in bank),[]))
    raw = (root/"manifest.json").read_bytes()
    require(digest(raw)==MANIFESTS[run],"Unpinned manifest")
    m = json.loads(raw)
    require(m["release"]==RELEASE and m["run"]==run,"Wrong release")
    def document(key):
        raw=(archive/key).read_bytes()
        require(digest(raw)==m["files"][key]["sha256"],"Changed input "+key)
        return json.loads(raw)
    receipt=document(m["receipt"])
    require(int(receipt["observer_native_address"])-int(receipt["key_offset_base"])==HOME,"Wrong observer")
    versions=document(f"api/{run}/versions.json")
    binary=f"api/{run}/version-entries.bin"
    offsets=versions["offsets"][:STOP+2]
    require(versions["observer"]==receipt["observer_native_address"] and versions["entry_bytes"]==9
            and versions["entries_sha256"]==m["files"][binary]["sha256"]
            and (archive/binary).stat().st_size==m["files"][binary]["bytes"],"Wrong reading index")
    with (archive/binary).open("rb") as f:
        prefix=f.read(9*offsets[-1])
    reports={}
    for v,(a,b) in enumerate(zip(offsets,offsets[1:])):
        for address,code in struct.iter_unpack("<QB",prefix[9*a:9*b]):
            if address in heard:
                require(address not in reports,"Duplicate first reading")
                reports[address]=[v,*divmod(code,4)]
    require(set(reports)==heard,"A named source left the declared window")

    geom=document(f"{run}/material/geometry.json")
    with ExitStack() as stack:
        width={"keys.u64":8,"neighbors.u32":12,"reverse.u8":3,"rows.u8":48,"core-mask.u8":1}
        arrays={}
        for f in width:
            p=root/"material"/f
            require(p.stat().st_size==m["files"][f"{run}/material/{f}"]["bytes"],"Wrong native extent")
            arrays[f]=stack.enter_context(mmap.mmap(stack.enter_context(p.open("rb")).fileno(),0,access=mmap.ACCESS_READ))
        count=m["owners"]
        def key(i):
            return struct.unpack_from("<Q",arrays["keys.u64"],8*i)[0]
        def address(offset):
            a,b=0,count
            while a<b:
                c=(a+b)//2
                if key(c)<offset:
                    a=c+1
                else:
                    b=c
            require(a<count and key(a)==offset,"Source missing from cut")
            return a
        def word(i,name):
            w=width[name]
            return arrays[name][i*w:(i+1)*w]
        touched={}
        @cache
        def native(i):
            require(0<=i<count and word(i,"core-mask.u8")==b"\x01","Trace left core")
            r=word(i,"rows.u8")
            require(r[47]==1,"Incomplete row")
            peers=struct.unpack("<III",word(i,"neighbors.u32"))
            back=word(i,"reverse.u8")
            touched[key(i)]=struct.pack("<Q",key(i))+r+back
            return peers,back,r
        @cache
        def enrolled(i):
            peers,backs,rows=native(i)
            out={}
            for s,peer in enumerate(peers):
                if not (rows[7]>>s)&1:
                    continue
                other,back,r=native(peer)
                back_slot=backs[s]
                require(back_slot<3 and other[back_slot]==i and back[back_slot]==s,
                        "Nonreciprocal native port")
                if not (r[7]>>back_slot)&1:
                    continue
                x,y=rows[4+s],r[4+back_slot]
                rank=struct.unpack_from("<H",rows,8+2*s)[0]
                require(x>>4 in (0,1) and y==(x&240)|((x&3)<<2)|((x>>2)&3)
                        and rank>0 and rank==struct.unpack_from("<H",r,8+2*back_slot)[0],
                        "Endpoint reads differ")
                out[s]=peer
            return out
        home=address(HOME)
        require(home==geom["center_index"],"Wrong view centre")
        for bank in sources.values():
            for left,right in bank:
                a,b=map(address,(left,right))
                slot,= (s for s,peer in enrolled(a).items() if peer==b)
                require(native(a)[2][4+slot]>>4==1,"Tagged birth not strict")
        recovered={}
        for origin in sorted(heard):
            source=address(origin)
            v,seen_slot,load=reports[origin]
            require(native(source)[2][0]==load,"First-load report does not match its origin")
            d={source:0}
            todo=deque([source])
            while todo:
                a=todo.popleft()
                if d[a]>=v:
                    continue
                for b in enrolled(a).values():
                    if b not in d:
                        d[b]=d[a]+1
                        todo.append(b)
            require(d.get(home)==v,"Tagged source distance differs at receiver")
            (s,current),*_= [(s,b) for s,b in sorted(enrolled(home).items()) if d.get(b)==v-1]
            require(s==seen_slot,"Central sender differs")
            path=[HOME,key(current)]
            while current!=source:
                _,current=next((s,b) for s,b in sorted(enrolled(current).items()) if d.get(b)==d[current]-1)
                path.append(key(current))
            require(len(path)==v+1,"Broken route")
            recovered[origin]={"version_slot_load":[v,seen_slot,load],"receiver_to_origin":path}
    return {"manifest_sha256":MANIFESTS[run],"receiver":HOME,"indexed_prefix_sha256":digest(prefix),
            "native_rows_sha256":digest(b"".join(v for _,v in sorted(touched.items()))),"reports":recovered}


def compare(sources,reports):
    out={}
    fixed_namespace=[(0,0),(0,1),(1,0),(1,1)]
    for label,bank in sources.items():
        v=[[reports[address]["version_slot_load"][0] for address in pair] for pair in bank]
        # This adapter gives a simulated tag the named path of its fixed
        # native origin. Each source copy carries the same admitted coin
        # and label. A paired fact is admitted only after both copies.
        cuts={}
        for t in sorted({q for pair in v for q in pair}):
            native=[(b,i) for b,pair in enumerate(v) for i,k in enumerate(pair) if k<=t]
            ready=[b for b,pair in enumerate(v) if max(pair)<=t]
            words=[[c[b] for b in ready] for c in fixed_namespace]
            cuts[t]={"native_endpoint_count":len(native),"two_end_births_confirmed":ready,
                     "distinct_joint_words":len({tuple(w) for w in words}),
                     "joint_correlation_observable":len(ready)==2}
        require(sum(c["joint_correlation_observable"] for c in cuts.values())==1,"Wrong verified receiver window")
        for t,c in cuts.items():
            # Reweight the set of four allowed shot transcripts; their 1D
            # marginals are held fixed. Incomplete screens agree exactly.
            projections=[tuple(word[b] for b in c["two_end_births_confirmed"]) for word in fixed_namespace]
            weights=dict.fromkeys(projections,0)
            for w,a,b in zip(projections,(4,4,4,4),(6,2,2,6),strict=True):
                weights[w]+=b-a
            require(any(weights.values())==c["joint_correlation_observable"],"Single-birth or alias control failed")
        out[label]={"birth_endpoint_first_versions":v,"receiver_cuts":cuts,
                    "comparison_after_both_births":{"matched_reference_score_contrast":"-log(3)/4 nats",
                    "same_per_birth_marginals":True,
                    "expected_weights_over16":{"independent":[4,4,4,4],"more_agreement":[6,2,2,6]}}}
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,default=ARCHIVE)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    sources=fixture()
    reads={run:acquire(args.archive,run,sources) for run in MANIFESTS}
    low,high=reads.values()
    require(low["reports"]==high["reports"] and low["indexed_prefix_sha256"]==high["indexed_prefix_sha256"],
            "Cuts disagree on the named source paths")
    trace={"release":RELEASE,"cuts":reads,"sources":sources,"receiver_controls":compare(sources,low["reports"]),
           "scope":"Original bytes contain first origins, ingress slots and sharp load. The separate paired-coin tags are commissioned on matched transcripts. Appointments are not proper time or physical stress."}
    out=json.dumps(trace,indent=2)+"\n"
    if args.verify:
        require((HERE/"late-collar-readout.json").read_text()==out,"Late comparison changed")
        print("Verified both archives, eight named receiver paths and the held complete-pair comparison.")
    else:
        print(out,end="")


if __name__=="__main__":
    main()
