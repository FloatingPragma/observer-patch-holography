"""Read the winding echo and the low stationary lines on the same charged circuit."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import asin, atan2, ceil, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply


SHOTS = 2**22
SIZE = 36
TIMES = (F(1,3), F(2,3), F(1))


def span(e):
    a,b,c = sorted(e)
    return (c-a)/(b-a)


def outward(v):
    return [float(np.nextafter(float(v[0]), -np.inf)),float(np.nextafter(float(v[1]), np.inf))]


def laboratory():
    masses = list(map(F, ("0.51099895069","105.6583755","1776.93")))
    errors = list(map(F, ("0.00000000016","0.0000023","0.09")))
    corners = list(product(*[(x-d,x+d) for x,d in zip(masses,errors)]))
    direct = [span(c) for c in corners]
    # Enclose the square root of a rational at 12 decimal places using integer squares.
    from math import isqrt
    def root_bounds(q):
        den = 10**12
        n = isqrt((q.numerator*den**2)//q.denominator)
        return F(n,den),F(n+1,den)
    roots = [span(vals) for c in corners for vals in product(*map(root_bounds,c))]
    return (min(direct),max(direct)),(min(roots),max(roots))


def fraction_interval(pair):
    return dict(exact=list(map(str,pair)),decimal=outward(pair))


def integer_circulation(lab):
    # For 0<g<9 the sorted span is (9+g)/(9-g). For g>9 it is 2g/(g-9).
    ranges = []
    for inverse in (lambda r: 9*(r-1)/(r+1), lambda r: 9*r/(r-2)):
        lo,hi = sorted(map(inverse,lab))
        assert ceil(lo)>hi
        ranges.append(fraction_interval((lo,hi)))
    return ranges


def echo_readings(data, rng):
    # Independent clocks and two polarities of the quadrature receiver on fresh copies.
    # There are fewer than 240 scalar Bernoulli estimates in the entire clock experiment.
    err = sqrt(log(2*240/.01)/(2*SHOTS))
    def count(p):
        return int(rng.binomial(SHOTS,np.clip(p,0,1)))
    timers=[]
    for t in TIMES:
        counts = [count(np.sin(float(t)/2)**2) for _ in data["clocks"]]
        bands = [[2*asin(sqrt(max(0,k/SHOTS-err))),2*asin(sqrt(min(1,k/SHOTS+err)))] for k in counts]
        common = [max(b[0] for b in bands),min(b[1] for b in bands)]
        assert common[0]<=float(t)<=common[1]
        timers.append(dict(time=str(t),clicks=counts,bracket=common))
    banks=[]
    for c in data["cases"]:
        e0 = c["echo"][1]["energy144"]
        a0 = c["echo"][1]["away144"]
        g = sum(c["initial_rim_twice"])/2
        lines=[]
        for arm in c["echo"]:
            w=arm["w"]
            observed=F(arm["energy144"]-e0,144)
            assert observed==F(arm["away144"]-a0,144)
            expected = F(3,2)*w*w+F(int(g),6)*w if c["tag"]==5 else F(0)
            assert observed==expected
            rows=[]
            for t,clock in zip(TIMES,timers):
                z=np.exp(-1j*float(t*observed))
                # Early erase restores the same field prior to the timed operation.
                x,y=count((1+z.real)/2),count((1+z.imag)/2)
                estimate=complex(2*x/SHOTS-1,2*y/SHOTS-1)
                phase=-atan2(estimate.imag,estimate.real)
                radius=asin(2*sqrt(2)*err/abs(estimate))
                phase_box=(phase-radius,phase+radius)
                slope=sorted(q/u for q,u in product(phase_box,clock["bracket"]))
                assert slope[0]<=float(observed)<=slope[-1]
                rows.append(dict(time=str(t),clicks=[x,y],p_exact=[(1+z.real)/2,(1+z.imag)/2],
                                 phase=[*phase_box],slope=[slope[0],slope[-1]]))
            train,held=rows[1],rows[2]
            prediction=sorted(v*t for v,t in product(train["slope"],timers[2]["bracket"]))
            assert max(prediction[0],held["phase"][0])<=min(prediction[-1],held["phase"][1])
            lines.append(dict(w=w,rate=str(observed),after_subtracting_measured_field_work=str(observed-expected),
                              parked_off_rim_rate=str(F(arm["away144"]-a0,144)),
                              away_stock_and_incident_outward_twice=[arm["away_stock"],arm["away_incident_outward_twice"]],
                              readings=rows,held_phase_from_training=[prediction[0],prediction[-1]]))
        banks.append(dict(tag=c["tag"],colour_winding=c["coil"],initial_circulation=int(g),
                          common_energy_units=str(F(e0,144)),lines=lines))
    return dict(shots_per_probability=SHOTS,seed=2026121103,simultaneous_coverage=.99,
                neutral_clocks=timers,panels=banks)


def potential(twice,n):
    # n=6k+r counts directed hops, including all flux records of complete turns.
    k,r=divmod(n,6)
    return F(sum((v+6*(k+int(i<r)))**2-v*v for i,v in enumerate(twice)),144)


def sturm(v,x,lower,cut_ends=None):
    before,last,sign_last,changes=F(0),F(1),1,0
    if cut_ends is None:
        cut_ends={0,len(v)-1}
    for i,val in enumerate(v):
        term=(val-x-(F(1,2) if lower and i in cut_ends else 0))*last-before/4
        sign=int(term>0)-int(term<0)
        if sign:
            changes+=int(sign!=sign_last)
            sign_last=sign
        before,last=last,term
    assert last
    return changes


def release(c,targets):
    baseline=dict(c["walking_energies144"])[0]
    twice=c["initial_rim_twice"]
    for n,meter in c["walking_energies144"]:
        assert potential(twice,n)==F(meter-baseline,144)
    v=[potential(twice,n) for n in range(-SIZE,SIZE+1)]
    diagonal=np.array(v,dtype=float)
    off=np.full(2*SIZE,-.5)
    energy,vectors=eigh_tridiagonal(diagonal,off)
    # Fixed before the laboratory comparison: all lines below the larger of
    # the two diagonal energies witnessed on one complete tour.
    cutoff=max(potential(twice,-6),potential(twice,6))
    # 2ab >= -a²-b² lowers the diagonal by 1/2 on each side of each cut bond.
    # Jensen bounds the electric field outside. Each directed hop changes its sum by 3.
    g=abs(F(sum(twice),2))
    exterior=(3*(SIZE+1)-g)**2/216-F(sum(i*i for i in twice),144)-F(3,2)
    assert exterior>cutoff
    count=sturm(v,cutoff,False)
    assert count==sturm(v,cutoff,True)==int(sum(energy<cutoff))
    bounds=[]
    node_exclusions=[]
    denominator=10**8
    for i,x in enumerate(energy[:count]):
        middle=round(x*denominator)
        low,high=F(middle-2,denominator),F(middle+2,denominator)
        assert sturm(v,low,True)==i and sturm(v,high,False)==i+1
        bounds.append((low,high))
    source=SIZE+1
    # A true eigenvector vanishing at n=1 would supply nonzero Dirichlet
    # eigenvectors on both halves. On each half bracket its one exterior cut.
    for low,high in bounds:
        excludes=[]
        left,right=v[:source],v[source+1:]
        for name,half,ends in (("left",left,{0}),("right",right,{len(right)-1})):
            if sturm(half,low,False,ends)==sturm(half,high,True,ends):
                excludes.append(name)
        assert excludes
        node_exclusions.append(excludes)
    source_weights=vectors[source,:]**2
    # At one fixed physical station the return probability is independent of the energy zero.
    sparse=diags([off,diagonal,off],[-1,0,1],format="csr")
    launch=np.eye(1,len(v),source).ravel()
    returns=[]
    for t in (F(1,3),F(1),F(5),F(13)):
        amp=(expm_multiply(-1j*float(t)*sparse,launch))[source]
        separate=np.exp(-1j*float(t)*energy)@source_weights
        assert abs(amp-separate)<1e-12
        returns.append([str(t),abs(amp)**2])
    matched=[]
    for observed in targets:
        distances=[]
        for i,j,k in combinations(range(count),3):
            b=[bounds[m] for m in (i,j,k)]
            # The span increases with the first and last line and decreases with the middle.
            low=span((b[0][0],b[1][1],b[2][0]))
            high=span((b[0][1],b[1][0],b[2][1]))
            dist=max(observed[0]-high,low-observed[1])
            assert dist>0
            distances.append((dist,[i,j,k],(low,high)))
        dist,ids,span_box=min(distances)
        matched.append(dict(triples=len(distances),closest_zero_based=ids,span=outward(span_box),
                            separation_lower=np.nextafter(float(dist),-np.inf)))
    return dict(colour_winding=c["coil"],aperture=str(cutoff),exterior_lower=str(exterior),lines=count,
                line_bounds=[list(map(str,b)) for b in bounds],halves_excluding_a_node_at_n_1=node_exclusions,
                lowest_energies=energy[:3].tolist(),
                first_gap=float(energy[1]-energy[0]),first_second_gap_span=float(span(energy[:3])),
                launch_at_first_clockwise_gate_lowest_three_weights=source_weights[:3].tolist(),
                numerical_sharp_return_at_first_gate=returns,target_checks=matched)


def report(raw):
    direct,roots=laboratory()
    rng=np.random.Generator(np.random.PCG64(2026121103))
    full=[release(c,(direct,roots)) for c in raw["cases"] if c["tag"]==5]
    assert np.allclose(full[0]["lowest_energies"],full[2]["lowest_energies"],atol=1e-12,rtol=0)
    return dict(manifest_sha256=raw["manifest_sha256"],kernel_sha256=raw["kernel_sha256"],
                measured_native_contacts=raw["checked_chart_seams"],ring=raw["ring"],
                timer_receipts=raw["clocks"],laboratory_energy_span=fraction_interval(direct),
                laboratory_positive_root_span=fraction_interval(roots),
                required_abs_integral_circulation_direct=integer_circulation(direct),
                required_abs_integral_circulation_roots=integer_circulation(roots),
                echo=echo_readings(raw,rng),released=full)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("native",type=Path)
    args=p.parse_args()
    print(json.dumps(report(json.loads(args.native.read_bytes())),indent=2,allow_nan=False))
