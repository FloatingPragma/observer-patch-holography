"""Independent far-detector walks; the sampler receives no field or hit probabilities."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import betaincinv, betainccinv

HERE = Path(__file__).resolve().parent
TRIALS = 8192
# Three boards, three source-hit and three receiver-escape probabilities per board.
TAIL = .01 / (2 * 18)
DIRECTIONS = ((1,0,0),(1,1,0),(1,1,1))
# Receivers and confinement are chosen by the experiment's already public design.
PANELS = ((20,29,6),(80,59,16),(320,119,32))
DELTA = np.array((1,-1,256,-256,65536,-65536),dtype=np.int32)


def address(point,half):
    x,y,z = (half+i for i in point)
    return x+256*y+65536*z


def interior_board(half):
    box = np.zeros((256,256,256),dtype=np.bool_)
    box[1:2*half,1:2*half,1:2*half] = True
    return box.ravel()


def read_source(half,targets,inside,rng):
    ids = np.arange(TRIALS)
    pos = np.full(TRIALS,address((0,0,0),half),dtype=np.int32)
    visited = np.zeros((TRIALS,len(targets)),dtype=bool)
    boundary_exits = 0
    while len(pos):
        # Between changes of position the mark can hold repeatedly. Deleting
        # these holds preserves first arrival before an outer boundary.
        pos += DELTA[rng.integers(6,size=len(pos),dtype=np.uint8)]
        for j,target in enumerate(targets):
            at = pos==target
            if np.any(at):
                visited[ids[at],j] = True
        active = inside[pos]
        if not np.all(active):
            boundary_exits += int(np.count_nonzero(~active))
            ids,pos = ids[active],pos[active]
    assert boundary_exits==TRIALS
    return visited.sum(axis=0).tolist(), boundary_exits


def read_escape(target,inside,rng):
    # At the target t=0 a hold at the first offered comparison is a return.
    # Six of the 12 equally weighted appointment outcomes are holds.
    first = rng.integers(12,size=TRIALS,dtype=np.uint8)
    first_holds = int(np.count_nonzero(first>=6))
    pos = target + DELTA[first[first<6]]
    escaped,returned = 0,first_holds
    while len(pos):
        on_target = pos==target
        on_boundary = ~inside[pos]
        returned += int(np.count_nonzero(on_target))
        escaped += int(np.count_nonzero(on_boundary))
        active = ~(on_target|on_boundary)
        if not np.all(active):
            pos = pos[active]
        pos += DELTA[rng.integers(6,size=len(pos),dtype=np.uint8)]
    assert escaped+returned==TRIALS
    return escaped,returned,first_holds


def bounds(k):
    lo = float(betaincinv(k,TRIALS-k+1,TAIL)) if k else 0.
    hi = float(betainccinv(k+1,TRIALS-k,TAIL)) if k<TRIALS else 1.
    return [lo,hi]


def run():
    banks = {}
    for level,(cells,half,rad) in enumerate(PANELS):
        coords = [tuple(rad*i for i in q) for q in DIRECTIONS]
        targets = [address(q,half) for q in coords]
        inside = interior_board(half)
        seed = 202930+4*level
        counts,exits = read_source(half,targets,inside,np.random.default_rng(seed))
        board = {"source_seed":seed,"source_launches":TRIALS,"source_boundary_exits":exits,
                 "half":half,"targets":[]}
        for j,(point,addr,hits) in enumerate(zip(coords,targets,counts,strict=True)):
            s = seed+1+j
            escapes,returns,holds = read_escape(addr,inside,np.random.default_rng(s))
            board["targets"].append({"coordinate":point,"source_ever_hit":hits,"source_never_hit":TRIALS-hits,
                                     "source_hit_interval":bounds(hits),"receiver_seed":s,"receiver_starts":TRIALS,
                                     "escaped_before_next_visit":escapes,"returned":returns,"first_holds":holds,
                                     "escape_interval":bounds(escapes)})
        banks[str(cells)] = board
    # All walk counts have now been frozen in memory. Only now read the
    # primary model predictions for the independent comparison.
    original = HERE/"results.json"
    main = json.loads(original.read_bytes())
    for board in main["boards"]:
        data = banks[str(board["cells"])]
        assert data["half"]==board["collector_half_distance"]
        for target,direction in zip(data["targets"],DIRECTIONS,strict=True):
            ray=board["rays"]["".join(map(str,direction))]
            assert list(target["coordinate"])==ray["coordinates"][-1]
            escape = 1/ray["receiver_started_visits"][-1]
            hit = ray["expected_visits"][-1]*escape
            target.update(finite_hit=hit,finite_escape=escape,
                          hit_covered=target["source_hit_interval"][0]<=hit<=target["source_hit_interval"][1],
                          escape_covered=target["escape_interval"][0]<=escape<=target["escape_interval"][1])
    return {"schema":"oph.mv.row20.three-guides.review-trajectories.v1",
            "primary_sha256":sha256(original.read_bytes()).hexdigest(),
            "sampler_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "family_confidence":.99,"rate_count":18,"boards":banks}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    mode=cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--check",action="store_true")
    args=cli.parse_args()
    path=HERE/"review_trajectories.json"
    data=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.write:
        path.write_text(data)
    elif path.read_text()!=data:
        raise SystemExit("independent far-trajectory receipt differs")
    else:
        print("Reproduced all independent far-guide counts.")
