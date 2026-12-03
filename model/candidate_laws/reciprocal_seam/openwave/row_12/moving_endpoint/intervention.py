"""Flip one independent collar around the same held-stock booking on a complete 320-observer sphere.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, build_table
from model.candidate_laws.reciprocal_seam.particles.source_intervention import journals
from model.candidate_laws.reciprocal_seam.openwave.row_12.moving_endpoint.read import HERE,RUNS,rim_witness,require


def run(folder,table):
    native=NativePreparation(folder,table, release="20261201-coupled-v2")
    with np.load(RUNS/f"level2-seed{native.seed}.npz") as a:
        require(np.array_equal(native.untreated,a["primary_rows"]),"Unchanged native rows mismatch")
    quiet={i:(1,-1,-1,-1) for i in range(len(native.graph))}
    plain=native.run(quiet)
    arrays={"rows.u8":plain,"neighbors.u32":native.graph,"reverse.u8":native.reverse}
    for home in np.flatnonzero(plain[:,22]==1):
        home=int(home)
        slot=int(plain[home,23]);receiver=int(native.graph[home,slot])
        borders=[rim_witness(arrays,i) for i in (home,receiver)]
        common=set(tuple(e[:2]) for e in borders[0]["oriented_perimeter_buffer_indices_and_increments"])
        common &= set(tuple(e[:2]) for e in borders[1]["oriented_perimeter_buffer_indices_and_increments"])
        for a,b in sorted(common):
            if {a,b}&{home,receiver}:continue
            specs=[quiet,{**quiet,a:(2,-1,-1,-1),b:(0,-1,-1,-1)},
                         {**quiet,a:(0,-1,-1,-1),b:(2,-1,-1,-1)}]
            rows=[plain,native.run(specs[1]),native.run(specs[2])]
            if any(r[home,22]!=1 or r[home,2]!=1 or r[home,23]!=slot for r in rows):continue
            rims=[[rim_witness({**arrays,"rows.u8":r},s) for s in (home,receiver)] for r in rows]
            observed=[[r["base"] for r in pair] for pair in rims]
            if observed!=[[0,0],[1,1],[-1,-1]]:continue
            return compare(native,home,receiver,slot,[a,b],specs,rows,rims,folder)
    raise ValueError("No matched opposite winding control found")


def compare(native,home,receiver,slot,seam,specs,rows,rims,folder):
    back=int(native.reverse[home,slot])
    scheduled=folder/"scheduled"
    subprocess.run(["c++","-std=c++17","-O3",RUNS/"scheduled.cpp","-o",scheduled],check=True)
    snapshots=[]
    for r in rows:
        histories,commits=journals(native,r,scheduled,folder)
        reached=histories[receiver]!=65535
        snapshots.append({"whole_sphere_productive_commits":commits,"origins_reaching_receiver":int(reached.sum()),
                          "receiver_seal_version":int((histories[receiver,reached]>>4).max())+1,
                          "receiver_history_sha256":sha256(histories[receiver].tobytes()).hexdigest(),
                          "external_pair_initial_facts_in_receiver_history":[
                              [s,int(histories[receiver,s]>>2)&3,int(histories[receiver,s]>>4)] for s in seam]})
    require(all(x[2]<4095 for sn in snapshots for x in sn["external_pair_initial_facts_in_receiver_history"]),
            "Remote collar facts did not reach receiver")
    probes=[]
    for config,reference in zip(specs,rows):
        results=[]
        for trial in range(1,25):
            for blade in range(4):
                rr=native.run({**config,home:(1,trial,blade,-1)})
                require(np.array_equal(rr[:,:22],reference[:,:22]),"Pulse changed primary receipts")
                require(np.array_equal(rr[home,22:29],rows[0][home,22:29]),"Routing changed")
                copied=int(rr[receiver,37+back])
                require(copied==8+2*rr[home,31]+rr[home,32],"Receiving read differs")
                results.append(copied)
        probes.append(results)
    changes=[sum(a!=b for a,b in zip(probes[0],out)) for out in probes]
    return {"law":"Reciprocal Seam v3","level":2,"seed":native.seed,"source_receiver":[home,receiver],
            "changed_collaring_seam":seam,"arms":["two singles","double-vacancy","vacancy-double"],
            "signed_winding_before_and_at_booked_receiver":[[r["base"] for r in pair] for pair in rims],
            "direct_enlargements":[[r["one_face_enlargements"] for r in pair] for pair in rims],
            "distinct_signed_port_and_diagonal_blade_settings":96,
            "receiver_copy_mismatches_from_quiet":changes,"raw_and_corrected_receiver_copies_per_arm":probes,
            "preparation_journals":snapshots,"original_primary_sha256":native.untreated_hash}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--table",type=Path)
    cli.add_argument("--verify",action="store_true")
    args=cli.parse_args()
    with TemporaryDirectory() as temp:
        base=Path(temp)
        result=run(base,args.table or build_table(base))
    if args.verify:
        require(result==json.loads((HERE/"control.json").read_text()),"Control differs")
    else:print(json.dumps(result,indent=2))
