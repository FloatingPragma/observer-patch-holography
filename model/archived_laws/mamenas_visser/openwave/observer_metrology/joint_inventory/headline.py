"""Infer the invariant joint readouts from the recorded single-contact calibrations."""
import argparse
import json
import math
from collections import deque
from pathlib import Path

HERE = Path(__file__).resolve().parent


def cross(u, v):
    return [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]


def read_rotation(bank, shots):
    # Input circular-positive j, outputs circular-positive i and axial i.
    # The three-outcome spin mean is p(+) - p(-) = 2p(+) + p(axial) - 1.
    return [[(2*bank[j][i][0]+bank[j][i][1])/shots-1 for j in range(3)] for i in range(3)]


def spin_test(blocks, shots, component_error, align):
    matrices = [read_rotation(bank,shots) for bank in blocks]
    if align:
        aligned = []
        for m in matrices:
            cosine = (sum(m[i][i] for i in range(3))-1)/2
            sine = math.sqrt(1-cosine*cosine)
            aligned.append([[cosine,-sine,0],[sine,cosine,0],[0,0,1]])
        matrices = aligned
    trace_lower = min(sum(m[i][i] for i in range(3))-3*component_error for m in matrices)
    trace_upper = max(sum(m[i][i] for i in range(3))+3*component_error for m in matrices)
    angles = [math.acos(min(1,(trace_upper-1)/2)),math.acos(max(-1,(trace_lower-1)/2))]
    axes = [[(m[2][1]-m[1][2])/2,(m[0][2]-m[2][0])/2,(m[1][0]-m[0][1])/2] for m in matrices]
    axis_error = math.sqrt(3)*component_error
    lower = min(math.hypot(*cross(a,b))-axis_error*(math.hypot(*a)+math.hypot(*b))-axis_error**2
                for a,b in zip(axes,axes[-1:]+axes[:-1]))
    if trace_lower<=1 or lower<=0:
        raise ValueError("the observed angles and axes do not identify the joint-meter space")
    return {"all_angle_radians":list(map(lambda x:round(x,10),angles)),
            "min_neighbour_cross_lower":round(lower,10),
            "all_one_end_trace_colour_fidelities":[round((trace_lower/3)**2,10),round((trace_upper/3)**2,10)],
            "edge_01_z_read_from_plus_z":round(matrices[0][2][2],10)}


def position_test(labs):
    # Each retained record contains both signs followed by the four sector words.
    bounds = {}
    for field in ("retained","separate_delivery"):
        lower,upper = 1,0
        for lab in labs:
            for signs in lab[field]:
                shots = sum(map(sum,signs))
                move = sum(row[2] for row in signs)/shots
                # 2 labs, 12 edges, 2 instruments. Allocate 0.5% to this family.
                err = math.sqrt(math.log(2*48/.005)/(2*shots))
                lower,upper = min(lower,max(0,move-err)),max(upper,min(1,move+err))
        bounds[field] = [round(lower,10),round(upper,10)]
    if bounds["retained"][0]<=0 or bounds["separate_delivery"][1]>=bounds["retained"][0]:
        raise ValueError("mobile and bypassed addresses were unresolved")
    return bounds


def inventory_orbits(edges):
    unseen = set(range(2**12))
    sizes = []
    while unseen:
        start = min(unseen)
        todo = [start]
        unseen.remove(start)
        count = 0
        while todo:
            word = todo.pop()
            count += 1
            for a,b in edges:
                mask = (1<<a)|(1<<b)
                other = word^mask if (word&mask).bit_count()==1 else word
                if other in unseen:
                    unseen.remove(other)
                    todo.append(other)
        if count!=math.comb(12,start.bit_count()):
            raise ValueError("equal sector inventories fail to communicate")
        sizes.append([start.bit_count(),count])
    return sorted(sizes)


def board_meters(cells, external):
    neighbours = [set() for _ in range(cells)]
    for a,b in external:
        p,q = a//12,b//12
        neighbours[p].add(q)
        neighbours[q].add(p)
    reached = {0}
    queue = deque([0])
    while queue:
        for other in neighbours[queue.popleft()]-reached:
            reached.add(other)
            queue.append(other)
    if len(reached)!=cells:
        raise ValueError("the cell copies do not share a connected contact network")
    return {"ports":12*cells,"distinct_inventory_readings":12*cells+1,
            "ordinary_only_address_dimension":f"2^{12*cells}"}


def calculate(inputs, align=False):
    n = inputs["shots_per_spin_bank"]
    # One half of the 1% error budget covers 864 primitive binomial frequencies.
    epsilon = math.sqrt(math.log(2*864/.005)/(2*n)) + 5.1e-14
    observed = {}
    for lab in inputs["spin_labs"]:
        observed[str(lab["seed"])] = [spin_test(sector,n,3*epsilon,align) for sector in lab["sectors"]]
    return {"spin_component_error":round(3*epsilon,12),"spin_labs":observed,
            "moving_tag_99pct":position_test(inputs["address_labs"]),
            "cell_orbits_inventory_size":inventory_orbits(inputs["edge_order"]),
            "boards":{k:board_meters(int(k),v) for k,v in inputs["external_seams"].items()}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--emit",action="store_true")
    p.add_argument("--mutate",action="store_true",help="align every ordinary turn to a common spin axis")
    args=p.parse_args()
    try:
        result=calculate(json.loads((HERE/"INPUT.json").read_text()),args.mutate)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    rendered=json.dumps(result,indent=2,ensure_ascii=False)+"\n"
    if args.emit:
        print(rendered,end="")
    elif rendered!=(HERE/"RECEIPT.json").read_text():
        raise SystemExit("joint-meter receipt differs")
    else:
        print("PASS: every protected bare-stock readout is calibrated by total sector inventory.")
