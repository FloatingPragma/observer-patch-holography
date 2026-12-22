"""Read and close the four pre-enrolled source components on the original drive."""
import argparse
import base64
from collections import Counter, deque
from hashlib import sha256
import os
from pathlib import Path

import numpy as np
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import operators
from .common import FORMATION,HERE,archives,frame,result_file

SEEDS={6:[0],12:[0],13:[0,31807]}
LIMIT=4096


def address(component,links,inside,source,port):
    graph={12*c+p:[] for c in component for p in range(12)}
    for c in component:
        for a,b in inside:
            graph[12*c+a].append(12*c+b);graph[12*c+b].append(12*c+a)
    for u,p,v,q in links:
        graph[12*u+p].append(12*v+q);graph[12*v+q].append(12*u+p)
    queue=deque([12*source+port]);distance={queue[0]:0}
    while queue:
        u=queue.popleft()
        for v in graph[u]:
            if v not in distance:distance[v]=distance[u]+1;queue.append(v)
    assert len(distance)==12*len(component)
    return dict(sorted(Counter(distance.values()).items()))


def explore(level,seed,cfg,gates,signs,op,rows):
    def record(owner):
        key=str(owner)
        if key not in rows:
            g=os.pread(gates.fileno(),3,3*owner);s=os.pread(signs.fileno(),3,3*owner)
            if min(len(g),len(s))<3:raise ValueError("incomplete selected gate or primary sign row")
            rows[key]={"gates":g.hex(),"external":s.hex()}
        data=rows[key]
        return bytes.fromhex(data["gates"]),bytes.fromhex(data["external"])
    queue=deque([seed]);seen={seed};done=[];cut=[];links=set()
    while queue and len(done)<LIMIT:
        c=queue.popleft();done.append(c)
        words,obs=record(c)
        for j,b in enumerate(words):
            p,q=b&15,b>>4
            if max(p,q)>=12:raise ValueError("invalid material port")
            other,k=peer(cfg,level,c,j);reverse,other_signs=record(other)
            if peer(cfg,level,other,k)!=(c,j) or reverse[k]!=(16*p+q):
                raise ValueError("selected gate has inconsistent reciprocal endpoint")
            if (obs[j]^other_signs[k])&15:raise ValueError("reciprocal AB signs disagree")
            if q==op[p]:
                cut.append([c,j,other,k])
            else:
                links.add((c,p,other,q) if c<other else (other,q,c,p))
                if other not in seen:queue.append(other);seen.add(other)
    result={"seed":seed,"owners":sorted(done),"frontier":list(queue),"active_undirected_links":sorted(links),
            "all_inert_outgoing_slots":sorted(cut)}
    if not queue:
        # The enrolled decay collector occupies port 1; the separately archived
        # activation at owner 31,807 was acquired at port 8.
        start_port=8 if seed==31807 else 1
        result["source_port"]=start_port
        result["accessible_port_shells"]=address(done,links,cfg["internal_seams"],seed,start_port)
    return result


def run(folder):
    manifest,cfg,fingerprint=archives(folder);geometry=frame()
    loss=[[float(np.linalg.norm((sum(operators(i,j,1)))[1:,0])**2) for j in range(12)] for i in range(12)]
    for i in range(12):
        for j in range(12):
            assert ((loss[i][j]+loss[j][i])==0)==(j==geometry["antipodes"][i])
    geometry["ordered_maximal_turn_blank_orthogonal_probabilities"]=loss
    out={}
    for level,seeds in SEEDS.items():
        rows={};sources=[]
        with (folder/f"L{level}.gates").open("rb") as gate,(folder/f"L{level}.external").open("rb") as ext:
            for seed in seeds:
                sources.append(explore(level,seed,cfg,gate,ext,geometry["antipodes"],rows))
        out[str(level)]={"rows":dict(sorted(rows.items(),key=lambda kv:int(kv[0]))),"sources":sources}
    baseline=FORMATION/"reader.py"
    upstream=(folder/"protocol.json").read_bytes()
    return {"schema":"mv-formation-accessible-boundary-v1","formation_manifest_sha256":fingerprint,
            "protocol_original_base64":base64.b64encode(upstream).decode(),"geometry":geometry,"levels":out,
            "data_files":{f"L{l}.{s}":manifest["files"][f"L{l}.{s}"] for l in SEEDS for s in ("gates","external")},
            "local_sources":{str(p.relative_to(HERE.parents[6])):sha256(p.read_bytes()).hexdigest()
              for p in (HERE/"DESIGN.md",HERE/"common.py",Path(__file__),baseline,
                        HERE.parents[3]/"candidate.py",FORMATION/"reference.py",
                        HERE.parent/"front.py",FORMATION/"execute.cpp",FORMATION/"README.md")}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path)
    p.add_argument("--write",action="store_true");a=p.parse_args()
    result_file(HERE/"components.json",run(a.archive),a.write)
