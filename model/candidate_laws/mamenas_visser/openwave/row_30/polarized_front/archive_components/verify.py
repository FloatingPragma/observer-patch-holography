"""Independent standard-library proof from enrolled bytes; optionally check membership on the original drive."""
import argparse
from base64 import b64decode
from bisect import bisect_left
from collections import Counter, deque
from hashlib import sha256
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[6]
ORIGINAL=ROOT/"model/experiments/mamenas_visser_formation/manifest.json"


def other(cfg,level,c,j):
    stack=[]
    while level:
        parent,child=divmod(c,4)
        if child==3:
            c,j=4*parent+(j+1)%3,1
            break
        if j==1:
            c,j=4*parent+3,(child+2)%3
            break
        end=(j==0);stack.append(end)
        c,j=parent,child if end else (child-1)%3
        level-=1
    else:c,j=cfg["root_neighbor"][c][j],cfg["root_reciprocal_slot"][c][j]
    for left in reversed(stack):
        c,j=4*c+((j+1)%3 if left else j),2 if left else 0
    return c,j


def gate_frame(x,cfg):
    sym=x["golden_frame"];gold=(1+math.sqrt(5))/2
    lookup={0:0,1:1,-1:-1,2:gold,-2:-gold}
    pts=[[lookup[k] for k in v] for v in sym]
    near={(a,b) for a in range(12) for b in range(a+1,12) if abs(math.dist(pts[a],pts[b])-2)<1e-12}
    assert near==set(map(tuple,cfg["internal_seams"]))
    opp=[sym.index([-k for k in v]) for v in sym]
    assert opp==x["antipodes"] and all(opp[opp[i]]==i for i in range(12))
    for i,a in enumerate(pts):
        for j,b in enumerate(pts):
            cross=[a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3] for k in range(3)]
            rot=[math.pi/5*(math.sqrt(2)*(u+v)/4+w/4) for u,v,w in zip(a,b,cross)]
            angle=math.hypot(*rot);cs=math.cos(angle)
            xhand=cs+(1-cs)*(rot[0]/angle)**2 if angle else 1
            actual=x["ordered_maximal_turn_blank_orthogonal_probabilities"][i][j]
            assert abs(actual-(1-xhand*xhand))<2e-15
            assert (angle==0)==(j==opp[i])
    return opp


def check(c, census=None):
    m=json.loads(ORIGINAL.read_bytes());src=m["files"];cfg_bytes=b64decode(c["protocol_original_base64"])
    assert sha256(ORIGINAL.read_bytes()).hexdigest()==c["formation_manifest_sha256"]
    assert sha256(cfg_bytes).hexdigest()==src["protocol.json"]["sha256"]
    for path,h in c["local_sources"].items():assert sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    assert cfg_bytes and c["data_files"]=={k:v for k,v in src.items() if k in c["data_files"]}
    cfg=json.loads(cfg_bytes);opp=gate_frame(c["geometry"],cfg)
    sourcekey="model/candidate_laws/mamenas_visser/candidate.py"
    assert c["local_sources"][sourcekey]==cfg["candidate_sha256"]
    incomplete=0;boundary=0;minus=0
    for depth,record in c["levels"].items():
        level=int(depth);rows=record["rows"]
        for s in record["sources"]:
            seed=s["seed"];active=set();cut=set();seen={seed};queue=deque([seed])
            while queue:
                v=queue.popleft();raw=rows[str(v)];gate=bytes.fromhex(raw["gates"]);sign=bytes.fromhex(raw["external"])
                assert len(gate)==len(sign)==3
                for j,z in enumerate(gate):
                    w,k=other(cfg,level,v,j);ref=rows[str(w)]
                    b=bytes.fromhex(ref["gates"])[k];p,q=z%16,z//16
                    assert max(p,q)<12 and 0<=w<20*4**level and (v,j)==other(cfg,level,w,k)
                    assert b==q+16*p,"reciprocal material labels"
                    reverse=bytes.fromhex(ref["external"])[k]
                    assert sign[j]%16==reverse%16,"reciprocal comparison signs"
                    if opp[p]==q:
                        cut.add((v,j,w,k));minus+=(sign[j]%16).bit_count()
                        boundary+=1
                    else:
                        active.add((v,p,w,q) if v<w else (w,q,v,p))
                        if w not in seen:queue.append(w);seen.add(w)
            assert not s["frontier"] and seen==set(s["owners"])
            assert cut==set(map(tuple,s["all_inert_outgoing_slots"]))
            assert all(w not in seen for v,j,w,k in cut)
            assert active==set(map(tuple,s["active_undirected_links"]))
            start=(seed,8 if seed==31807 else 1)
            assert s["source_port"]==start[1]
            graph={(owner,p):set() for owner in seen for p in range(12)}
            for v in seen:
                for p,q in cfg["internal_seams"]:graph[v,p].add((v,q));graph[v,q].add((v,p))
            for v,p,w,q in active:graph[v,p].add((w,q));graph[w,q].add((v,p))
            dist={start:0};queue=deque([start])
            while queue:
                u=queue.popleft()
                for v in graph[u]:
                    if v not in dist:queue.append(v);dist[v]=dist[u]+1
            assert Counter(dist.values())=={int(k):v for k,v in s["accessible_port_shells"].items()}
            assert len(dist)==12*len(seen)
    if census is not None:
        assert census["formation_manifest_sha256"]==c["formation_manifest_sha256"]
        assert census["frame"]["antipodes"]==opp and set(census["files"])=={
            *(f"L{k}.gates" for k in (0,1,2,6,12,13)),*(f"L{k}.external" for k in (6,12,13))}
        for path,entry in census["files"].items():
            assert {k:entry[k] for k in ("bytes","sha256")}==src[path]
            if path.endswith(".gates"):
                d=entry["directed"];l=int(path.split(".")[0][1:])
                assert d["invalid"]==0 and sum(d.values())==entry["bytes"]==3*20*4**l
                assert d["inert_lower"]==d["inert_higher"]==entry["undirected_inert"]
                assert d["active_lower"]==d["active_higher"] and d["active_equal"]%2==0
                assert entry["undirected_gateways"]==entry["bytes"]//2
    return boundary,minus


def check_on_drive(folder,cert,census):
    assert (folder/"manifest.json").read_bytes()==ORIGINAL.read_bytes()
    for path,spec in census["files"].items():
        level,ext=path[1:].split(".");r=cert["levels"].get(level,{}).get("rows",{})
        expected={3*int(c):bytes.fromhex(s[ext]) for c,s in r.items()}
        # Use whole-record block lengths so no selected three-byte slice crosses a block boundary.
        addresses=sorted(expected);offset=0;dg=sha256();matched=0
        lay=cert["geometry"]["antipodes"]
        flag=bytes(int((i&15)<12 and (i>>4)<12 and lay[i&15]==i>>4) for i in range(256));n_inert=0
        with (folder/path).open("rb") as f:
            while chunk:=f.read(6*1024*1024):
                dg.update(chunk)
                for a in addresses[bisect_left(addresses,offset):bisect_left(addresses,offset+len(chunk))]:
                    assert chunk[a-offset:a-offset+3]==expected[a],(path,a)
                    matched+=1
                if ext=="gates":n_inert+=chunk.translate(flag).count(1)
                offset+=len(chunk)
        assert offset==spec["bytes"] and dg.hexdigest()==spec["sha256"] and matched==len(expected),path
        if ext=="gates":assert n_inert==2*spec["undirected_inert"]
        print(path,"selected rows",matched,"complete original SHA-256 agrees",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--archive",type=Path)
    p.add_argument("--mutate",action="store_true");p.add_argument("--components-only",action="store_true");a=p.parse_args()
    cert=json.loads((HERE/"components.json").read_bytes())
    full=None if a.components_only else json.loads((HERE/"census.json").read_bytes())
    if a.mutate:
        cert["levels"]["13"]["rows"]["31807"]["gates"]="a83011"
    boundary,minus=check(cert,full)
    if a.archive:
        if full is None:raise ValueError("use the complete census for drive verification")
        check_on_drive(a.archive,cert,full)
    print(f"Four components closed, {boundary} boundary arms, {minus} historical negative AB signs.")
