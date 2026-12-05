"""Measure observer 0's closed first-record histories on complete active spheres."""

import argparse
from collections import Counter, deque
from fractions import Fraction as F
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from .....engine import native_inputs
from ...volume_readout.level13_field_signal.aperture import ARCHIVE, RELEASE


HERE = Path(__file__).resolve().parent
MANIFESTS = (
    "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
)
RECEIVER = 0
ABSENT = 65535


def require(ok, message):
    if not ok:
        raise ValueError(message)


def shortest(ports, receiver):
    visited = {receiver:0}
    frontier = deque([receiver])
    while frontier:
        i = frontier.popleft()
        for _,j in ports[i]:
            j = int(j)
            if j not in visited:
                visited[j] = visited[i]+1
                frontier.append(j)
    return visited


def measure(archive, level, expected):
    name = f"level{level}"
    manifest_raw = (archive/name/"manifest.json").read_bytes()
    require(sha256(manifest_raw).hexdigest()==expected, "Changed active manifest")
    manifest = json.loads(manifest_raw)
    size = 20*4**level
    require(manifest["release"]==RELEASE and manifest["run"]==name
            and manifest["closure_certified"] is True
            and manifest["owners"]==manifest["reporting_owners"]==size,
            "Uncertified or incomplete preparation")
    rel = manifest["journal"]
    registered = manifest["files"][rel]
    with (archive/rel).open("rb") as content:
        require(file_digest(content,"sha256").hexdigest()==registered["sha256"], "Journal receipt digest mismatch")
        content.seek(0)
        with np.load(content,allow_pickle=False) as pack:
            graph,rev,stocks,flux,first = (pack[k] for k in [
                "neighbors","reverse","primary_rows","electric","first_receipts"])
            require(int(pack["level"])==level and int(pack["seed"])==manifest["seed"]
                    and first.shape==(size,size) and first.dtype==np.uint16,
                    "Unexpected native journal table")
    ports,loads = native_inputs(graph,rev,stocks)
    require(np.asarray(graph).shape==(size,3), "Unexpected complete carrier")
    for i in range(size):
        for s,b in ports[i]:
            t=int(rev[i,s])
            require(int(graph[b,t])==i and int(rev[b,t])==s
                    and (t,i) in ports[b] and int(flux[i,s]) != -128
                    and int(flux[i,s])==-int(flux[b,t]),
                    "One-way enrollment or signed archive mismatch")
    words = first[RECEIVER]
    reached = {a:int(w)>>4 for a,w in enumerate(words) if w!=ABSENT}
    independently = shortest(ports,RECEIVER)
    require(reached==independently,"Actual first receipts differ from reciprocal BFS")
    require(all(int(first[a,RECEIVER])>>4==v for a,v in reached.items()),
            "Paired owners disagree on first arrival depth")
    require(int(words[RECEIVER]) & 3==3, "No identified home record")
    incoming = dict(ports[RECEIVER])
    for a,v in reached.items():
        w = int(words[a])
        load = w>>2&3
        require(load==int(loads[a]),"Received load differs from named source record")
        if v:
            supplier = incoming[w&3]
            prior = int(first[supplier,a])
            require(prior!=ABSENT and prior>>4==v-1 and (prior>>2&3)==load,
                    "Prior supporting read disagrees with receiver 0's record")
    latest = max(reached.values())
    hits = Counter(reached.values())
    seen, timeline = 0,[]
    for v in range(latest+1):
        old = seen
        added = hits[v]
        require(added>0, "Productive history has a gap")
        seen += added
        timeline.append({"local_version":v,"new_origin_records":added,"total_origin_records":seen,
                         "maximum_enrolled_hops":v, "new_over_previous_fraction":str(F(added,old)) if old else None})
    require(seen==len(reached) and latest>0, "No finite rate window")
    peak = max(hits.values())
    return {"level":level,"sphere_owners":size,"observer":RECEIVER,"manifest_sha256":expected,
            "journal_file_sha256":registered["sha256"],"reached_owners":seen,
            "not_reached_owners":sorted(set(range(size))-reached.keys()),
            "last_productive_version":latest,
            "elapsed_Planck_times_at_last_productive_version_under_agreed_clock":latest,
            "last_origins":sorted(a for a,v in reached.items() if v==latest),
            "mean_new_per_productive_version_excluding_home":str(F(seen-1,latest)),
            "mean_new_per_Planck_time_under_agreed_clock_excluding_home":str(F(seen-1,latest)),
            "maximum_new_in_one_local_version":peak,
            "versions_with_peak_new":sorted(v for v,n in hits.items() if n==peak),
            "hop_increment_each_productive_local_version":1,
            "local_history":timeline}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    result={"scope":"Observer 0's actual archived first records and reciprocal enrolled-hop reach.",
            "clock_for_presentation":{"source":"Agreed calibration for this observer's book, not inferred from receipt counts.",
                                      "Planck_times_per_committed_book_update":1,
                                      "local_origin":"Observer 0's first home record",
                                      "not_each_incoming_report_or_field_update":True},
            "release":RELEASE,"runs":[measure(args.archive,i,h) for i,h in enumerate(MANIFESTS,1)]}
    out=json.dumps(result,indent=2)+"\n"
    if args.verify:
        require(out==(HERE/"observer-reach.json").read_text(),"Reach receipt differs")
        print("Verified observer 0's complete journals, supplier readings, and enrolled-hop reach on Levels 1–4")
    else:
        print(out,end="")


if __name__=="__main__":
    main()
