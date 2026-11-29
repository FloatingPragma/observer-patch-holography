"""Select the two observer-facing calibration banks from their original receipts."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.row_30.retained_cycle.__main__ import cycle
from model.executable_model import carrier

HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parent.parent


def select():
    spin_file = HERE.parent/"conserved_charge"/"counts.json.gz"
    address_file = OPENWAVE/"row_20"/"comparison_green"/"results.json"
    spin = json.loads(gzip.decompress(spin_file.read_bytes()))
    location = json.loads(address_file.read_bytes())
    path = list(cycle())
    edges = [tuple(sorted((a,b))) for a,b in zip(path,path[1:]+path[:1])]
    labels = spin["source_and_analyzer_order"]
    labs = []
    for lab in spin["labs"]:
        sectors = []
        for s in (0,1):
            basis = [f"e{k}" for k in range(3*s,3*s+3)]
            circ = [basis[j]+"+i"+basis[k] for j,k in ((1,2),(0,2),(0,1))]
            banks = []
            for edge in edges:
                archived = lab["native_by_edge"][spin["edge_order"].index(list(edge))]
                banks.append([[[archived[labels.index(launch)][labels.index(read)]
                                for read in (circ[i],basis[i])] for i in range(3)] for launch in circ])
            sectors.append(banks)
        labs.append({"seed":lab["seed"],"admitted_booking_attempts":lab["admitted_booking_attempts"],
                     "refused_booking_attempts":spin["shots_per_binomial"]-lab["admitted_booking_attempts"],
                     "sectors":sectors})
    transport = []
    for lab in location["labs"]:
        chosen = [lab["comparison_sign_by_output_tags"][str(edge)]["(0, 1)"] for edge in edges]
        transport.append({"seed":lab["seed"],"retained":[c["retained"] for c in chosen],
                          "separate_delivery":[c["delivered"] for c in chosen]})
    boards = [carrier.cell(),*(carrier.federation(j) for j in range(3))]
    return {"ring":path,"edge_order":edges,"shots_per_spin_bank":spin["shots_per_binomial"],
            "spin_labs":labs,"address_labs":transport,"external_seams":{str(c.cells):c.external for c in boards},
            "original_sha256":{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in (spin_file,address_file)}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--emit",action="store_true")
    args=p.parse_args()
    result=json.dumps(select(),ensure_ascii=False,separators=(",",":"))+"\n"
    if args.emit:
        print(result,end="")
    elif result!=(HERE/"INPUT.json").read_text():
        raise SystemExit("calibration source selection differs")
    else:
        print("Selected original sign and spin banks reproduce.")
