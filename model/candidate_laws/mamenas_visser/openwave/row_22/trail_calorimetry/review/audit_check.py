"""Independent trail and Wilson-contour calculation. No author imports."""
import argparse
import json
import math
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.spatial.transform import Rotation

HERE=Path(__file__).resolve().parent.parent


def read(path):
    return json.loads(path.read_text())


def source_active(shift):
    eye=np.eye(3)
    a=np.roll(eye,shift,axis=1)/math.sqrt(3)
    results=[]
    for sign in (1,-1):
        v=(a+sign*a.T)/2
        probability=np.vdot(v,v).real
        if probability>1e-12:
            home=v.T@v/probability
            p=Fraction(float(np.trace(home@home))).limit_denominator(100)
            results.append((p, Fraction(float(probability)).limit_denominator(100)))
    # The t=1/2 warm host has purity 1/2. Both like-minus signs clip
    # even a crossed minus to zero. The mobile and host assays are independent.
    return sum(weight*(1-(1-p)/2*Fraction(1,4))/2 for p,weight in results)


def characteristic(angle,active):
    # Explicit binomial enumeration of every number of active turns during
    # an arrival on step 1…32. Arrival and the signed booking are independent.
    law=np.zeros(33)
    for step in range(1,33):
        for active_count in range(step+1):
            prob=math.comb(step,active_count)*active**active_count*(1-active)**(step-active_count)
            law[active_count]+=prob/2**step
    return np.dot(law/law.sum(),np.exp(1j*angle*np.arange(33)))


def rotation(vectors, edge, theta):
    a,b=sorted(edge)
    u,v=vectors[a%12],vectors[b%12]
    axis=-theta*(math.sqrt(2)*(u+v)/4 + np.cross(u,v)/4)
    return Rotation.from_rotvec(axis), float(np.linalg.norm(axis))


def contour(raw, inputs):
    p=8/27
    vectors=np.array(inputs["host_vectors"])
    slopes=[]
    measured=[]
    for board in raw["boards"]:
        path=board["path"]
        for index,sh in enumerate(board["shells"]):
            hops=sh["hops"]
            route=Rotation.identity()
            for a,b in zip(path[:hops],path[1:hops+1]):
                route=rotation(vectors,(a,b),inputs["theta"])[0]*route
            left,right=[rotation(vectors,e,inputs["theta"])[0] for e in sh["clock_edges"]]
            dirs=[r.as_rotvec()/np.linalg.norm(r.as_rotvec()) for r in (left,right)]
            L=route.as_matrix();overlap=np.dot(dirs[1],L@dirs[0])**2
            assert abs(overlap-sh["axial_yes"])<2e-11
            means=[(1-p)*np.eye(3)+p*r.as_matrix() for r in (left,right)]
            for t in raw["visits"]:
                lo,hi=[np.linalg.matrix_power(M,t) for M in means]
                real=np.trace(lo.T@L.T@hi@L)/3
                assert abs(real-sh["native_X"][str(t)])<2e-11
            for lab in raw["simulated_labs"].values():
                rec=lab["boards"][str(board["cells"])][index]
                measured.append(rec["axial"][0]/raw["shots"])
                if board["cells"]==1 and hops in (1,2):
                    ratios=[]
                    for t in ("1","2"):
                        r=rec["clock_reads"][t]
                        shade=lambda a:2*r[a][0]/raw["shots"]-1
                        ratios.append(shade("area_X")/shade("X"))
                    slopes.append(-math.log(ratios[1]/ratios[0])/hops)
    count=sum(len(b["shells"]) for b in raw["boards"])
    tests=len(raw["simulated_labs"])*(count*(1+3*len(raw["visits"]))+4)
    lower=min(measured)-math.sqrt(math.log(2*tests/.01)/(2*raw["shots"]))
    assert count==21 and lower>.00150 and min(slopes)>.65
    return count,lower,min(slopes),max(slopes)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate",action="store_true")
    options=parser.parse_args()
    ins=read(HERE/"INPUT.json"); hot=read(HERE/"RECEIPT.json")
    colour=read(HERE/"COLOUR_RECEIPT.json")
    a,b=source_active(0),source_active(1)
    assert (a,b)==(Fraction(11,24),Fraction(15,32))
    if options.mutate:
        b=a
    diffs=[]
    for cells,row in hot["carriers"].items():
        angles=row["active_angles"]
        for k,record in enumerate(colour["routes"][cells]):
            means=[]
            for label,activity in (("trace",a),("cyclic",b)):
                moments=[characteristic(v,float(activity)) for v in angles[:k]]
                for passes in (1,2):
                    value=sum((1-(m**passes).real)/3 for m in moments)
                    assert abs(record[label][str(passes)]["excess_clock_rungs_given_completion"]-value)<1e-9
                    if passes==1:means.append(value)
            difference=means[1]-means[0]
            assert abs(difference-record["cyclic_minus_trace_out"])<1e-9
        diffs.append((cells,difference))
    raw=read(HERE.parent/"wilson_contour"/"RECORDS.json")
    print("source booking",str(a),str(b),"terminal differences",diffs)
    print("contours, lower axial probability, area-control slope range",contour(raw,ins))


if __name__=="__main__":
    main()

