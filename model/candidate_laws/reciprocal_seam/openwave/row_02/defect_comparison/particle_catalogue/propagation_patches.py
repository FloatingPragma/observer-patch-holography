"""Build finite native adjacency fixtures for the explicitly added Z2 bond-flip comparison."""
import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

from ..inverse_catalogue import material
from .replay import HERE, screen_point
from .transport_topology import reporting_mask


PATCHES = {"l13": (1719147,573049,573054), "l202": (4293383343,1431127786,1431127797)}


def distances(graph, center, radius):
    visited={center:0}
    queue=deque([center])
    while queue:
        node=queue.popleft()
        if visited[node] < radius:
            for peer in graph[node]:
                if peer not in visited:
                    visited[peer]=visited[node]+1
                    queue.append(peer)
    return visited


def loop(graph, distance, first, second):
    """A fixed edge, then a simple 14-bond loop inside the five-ring region."""
    def search(path,seen):
        if len(path)==14:
            if first in graph[path[-1]] and max(distance[p] for p in path)>=4:
                return path+[first]
            return None
        for peer in graph[path[-1]]:
            if peer not in seen and distance[peer]<=5 and distance[peer]<=15-len(path):
                found=search(path+[peer],seen|{peer})
                if found is not None:
                    return found
        return None
    route=search([first,second],{first,second})
    if route is None:
        raise ValueError("Could not locate a complete small native circuit")
    return route


def edge(a,b):
    return (min(a,b),max(a,b))


def audit(graph,edges,path):
    """Read every boundary bond, independently read every enclosed incident star, then compare."""
    balls=[]
    for node in graph:
        dist=distances(graph,node,2)
        for radius in (0,1,2):
            sites={s for s,d in dist.items() if d<=radius}
            # Enrollment requires all three native ports at every enclosed station.
            if not all(len(graph[s])==3 for s in sites):
                continue
            boundary=[e for e in edges if (e[0] in sites)!=(e[1] in sites)]
            balls.append((sites,boundary))
    flips=set()
    calls=0
    phases=[]
    for k in range(len(path)):
        if k:
            flips.symmetric_difference_update({edge(path[k-1],path[k])})
        parked={edge(path[0],path[1])} if k else set()
        for label,register in (("delivered",flips),("parked",parked)):
            defects={s for s,n in graph.items() if sum(edge(s,p) in register for p in n)%2}
            expected=({path[0],path[k]} if label=="delivered" and 0<k<len(path)-1
                      else {path[0],path[1]} if label=="parked" and k else set())
            if defects!=expected:
                raise ValueError("Different measured endpoint set")
            for sites,cut in balls:
                measured=sum(link in register for link in cut)%2
                if measured!=len(sites & defects)%2:
                    raise ValueError("Contour parity disagrees with internal star readings")
                calls+=1
        phases.append({"bond_flips":k,"active_endpoints":[] if k in (0,len(path)-1) else [path[0],path[k]],
                       "parked_endpoints":[] if k==0 else [path[0],path[1]]})
    return {"balls_with_complete_incident_ports":len(balls),"radii":[0,1,2],
            "phases":len(path),"preparations":["path flip","park after first flip"],
            "all_measured_cut_and_enclosed_parities_equal":True,"comparisons":calls,"endpoints_by_phase":phases}


def patch(board,cache):
    import numpy as np
    hashes={}
    native,rows,keys=material(cache,board,hashes)
    core=reporting_mask(board,cache,native,hashes)
    component,start,first=PATCHES[board]
    idx=int(np.searchsorted(keys,start))
    if keys[idx]!=start or keys[native[idx,rows[idx,3]]]!=first or rows[idx,2]!=2:
        raise ValueError("Misidentified named native preparation")
    shell=distances(native,idx,8)
    if not all(s<len(core) and core[s] for s in shell):
        raise ValueError("Patch leaves the native reporting core")
    graph={int(keys[s]):sorted(int(keys[t]) for t in native[s] if t in shell) for s in shell}
    edges=sorted({edge(u,v) for u,ports in graph.items() for v in ports})
    if any(u not in graph[v] for u,ports in graph.items() for v in ports):
        raise ValueError("Asymmetric reciprocal gateway")
    radius={int(keys[s]):d for s,d in shell.items()}
    path=loop(graph,radius,start,first)
    if any(len(graph[s])!=3 for p in path for s in distances(graph,p,2)):
        raise ValueError("An intended contour needs an absent incident edge")
    return {"center":start,"component_id":component,"reference":f"{board} component {component}, forming seam {start}–{first}",
            "nodes":[screen_point(board,s) for s in sorted(graph)],"edges":edges,"path":path,
            "native_patch_radius":8,"maximum_path_distance_from_source":max(radius[s] for s in path),
            "validation":audit(graph,edges,path),"input_sha256":hashes}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--l13-cache",type=Path,required=True)
    parser.add_argument("--l202-cache",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=HERE.parents[7]/"experiment-atlas/LSS/data/propagation-patches.json")
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    body={"model":"Z2 bond-flip comparison on archived native adjacency","native_dynamics":False,
          "rule":"Toggle one edge register per prescribed step. Each station reads the parity of incident registers. The initial registers are all zero. The parked control stops after the first toggle.",
          "finite_implication":"In the mod-two sum of the enclosed star readings, each internal bond contributes twice and each crossing bond contributes once. The result equals the parity read on the enclosing cut.",
          "producer_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
          "boards":{b:patch(b,cache) for b,cache in (("l13",args.l13_cache),("l202",args.l202_cache))}}
    data=(json.dumps(body,separators=(",",":"),sort_keys=True)+"\n").encode()
    if args.verify:
        if data!=args.output.read_bytes():
            raise SystemExit("The published comparison differs from the native replay")
    else:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_bytes(data)
    for b,part in body["boards"].items():
        print(b,len(part["nodes"]),len(part["edges"]),len(part["path"])-1,
              part["maximum_path_distance_from_source"],part["validation"]["comparisons"])


if __name__=="__main__":
    main()
