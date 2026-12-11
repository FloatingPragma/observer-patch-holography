"""Energy-resolved inverse births at three marked bonds of the same charged two-body release."""
import argparse
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import expm
import sympy as sp

from ...face import digest
from ...measure import MASSES, ERRORS


HERE = Path(__file__).resolve().parent
WORDS = tuple(permutations(range(6),2))  # lower and upper locations
SCALE = 144
GRID = 10**10


def root_brackets(integers):
    """The exact integer characteristic polynomial changes sign at every disjoint bracket."""
    coefficients = [int(x) for x in sp.Matrix(integers.tolist()).charpoly().all_coeffs()]
    def sign(p):
        y, power = 1, 1
        for coefficient in coefficients[1:]:
            power *= GRID
            y = y*SCALE*p + coefficient*power
        return (y>0)-(y<0)
    means, vectors = np.linalg.eigh(integers.astype(float)/SCALE)
    intervals = []
    for e in means:
        center = round(e*GRID)
        a,b = center-2,center+2
        assert sign(a)*sign(b) == -1
        assert not intervals or intervals[-1][1]<F(a,GRID)
        intervals.append((F(a,GRID),F(b,GRID)))
    assert len(intervals)==len(coefficients)-1
    return means,vectors,intervals


def bracket(x):
    """Outward binary64 display of rational endpoints."""
    return [float(np.nextafter(float(a),direction)) for a,direction in zip(x,(-np.inf,np.inf),strict=True)]


def gap_fraction(intervals):
    # (middle-low)/(high-low) increases with middle and decreases with both ends.
    (a,b),(c,d),(e,f) = intervals
    assert b<c and d<e
    return (c-b)/(f-b),(d-a)/(e-a)


def nearest(intervals, admissible, lab, reverse=False):
    number, within, best = 0,[],None
    for indices in combinations(admissible,3):
        number+=1
        x = gap_fraction([intervals[k] for k in indices])
        if reverse:
            x = (1-x[1],1-x[0])
        distance = max(F(0),lab[0]-x[1],x[0]-lab[1])
        if distance==0:
            within.append(indices)
        if best is None or distance<best[0]:
            best=(distance,indices,x)
    return dict(tested=number,overlaps=within,closest_zero_based_indices=best[1],
                closest_gap_fraction=bracket(best[2]),separation_at_least=bracket((best[0],best[0]))[0])


def krylov_rank(matrix, v):
    """A nonzero determinant modulo a prime proves full rank over the rationals."""
    prime = 1000003
    n = len(matrix)
    cols = []
    for _ in range(n):
        cols.append(v)
        v = (matrix@v)%prime
    table = np.array(cols,dtype=np.int64)%prime
    row=0
    for i in range(n):
        pivots = np.flatnonzero(table[row:,i])
        if not len(pivots):
            continue
        j = row+int(pivots[0])
        table[[row,j]] = table[[j,row]]
        scaled=(table[row]*pow(int(table[row,i]),-1,prime))%prime
        table[row+1:] = (table[row+1:]-table[row+1:,i,None]*scaled)%prime
        row+=1
    return row


def measure(panel, lab):
    field = [[F(v) for v in links] for links in panel["fields_by_lower"]]
    electric = [sum(f*f for f in fields)/36 for fields in field]
    index = {6*l+u:k for k,(l,u) in enumerate(WORDS)}
    matrix = np.zeros((30,30),dtype=np.int64)
    separable = []
    for k,(l,u) in enumerate(WORDS):
        loads = [int(p in (l,u)) for p in range(6)]
        contrast = sum((loads[i]-loads[(i+1)%6])**2 for i in range(6))
        term=SCALE*(8*contrast+electric[l])
        assert term.denominator==1
        matrix[k,k]+=int(term)
        for i,dest in enumerate(panel["transitions"][str(6*l+u)]):
            k2=index[dest]
            # Independent exact action of the verified complete-word transposition.
            expected=tuple(i+1 if p==i else i if p==i+1 else p for p in (l,u))
            assert WORDS[k2]==expected
            matrix[k,k]+=SCALE//2
            matrix[k2,k]-=SCALE//2
        if (l-u)%6 not in (1,5):
            separable.append(k)
    assert np.array_equal(matrix,matrix.T) and len(separable)==18
    electric_only=min(electric)
    assert min(electric[WORDS[k][0]] for k in separable)==electric_only
    levels,modes,intervals=root_brackets(matrix)
    cut_ground=ground_only(matrix[np.ix_(separable,separable)])
    below=[i for i,v in enumerate(intervals) if v[1]<cut_ground[0]]
    assert all(intervals[i][0]>cut_ground[1] for i in range(len(below),30))
    # Free-fragment comparator on two independent copies. Subtract the blank
    # track, retain the field in the charged copy and calibrate the neutral separately.
    laplacian = np.diff(np.eye(6,dtype=int),axis=0)
    kinetic = (SCALE//2)*(laplacian.T@laplacian)
    charged = kinetic+np.diag([16*SCALE+int(SCALE*x) for x in electric])
    free = tuple(x+16 for x in ground_only(charged))
    below_free=[i for i,v in enumerate(intervals) if v[1]<free[0]]
    assert all(intervals[i][0]>free[1] for i in range(len(below_free),30))
    parent=np.diag([64*SCALE+int(SCALE*x) for x in electric])
    for i,neighbors in enumerate(panel["parent_transitions"]):
        for j in neighbors:
            parent[i,i]+=SCALE//2
            parent[j,i]-=SCALE//2
    assert np.array_equal(parent,charged+48*SCALE*np.eye(6,dtype=np.int64))
    parent_levels,parent_modes,parent_intervals=root_brackets(parent)
    work_span=(parent_intervals[0][0]-intervals[-1][1],parent_intervals[-1][1]-intervals[0][0])
    assert work_span[0]>0
    sources, details = [],[]
    for event in panel["formations"]:
        s=event["index"]
        svec=np.zeros(30,dtype=int)
        for coin in (0,1):
            terms=[z for z in event["branches"] if z["coin"]==coin]
            assert len(terms)==2 and len({z["collar"] for z in terms})==1
            v=np.zeros(30,dtype=int)
            for z in terms:
                v[index[z["word"]]]=z["amplitude_halves"]
            assert np.dot(v,v)==2
            if coin==0:
                svec=v
            else:
                assert np.array_equal(svec,v)
        assert krylov_rank(matrix,svec)==30
        coherent = svec/np.sqrt(2)
        sources.append(coherent)
        weights = (coherent@modes)**2
        which_way=F(sum(int(matrix[k,k]) for k in np.flatnonzero(svec)),2*SCALE)
        coherent_mean=F(int(svec@matrix@svec),2*SCALE)
        exchanged=np.abs(svec)
        even_mean=F(int(exchanged@matrix@exchanged),2*SCALE)
        assert coherent_mean-which_way==which_way-even_mean==F(1,2)
        peak=int(np.argmax(weights))
        assert peak in below and peak in below_free
        details.append(dict(marked_bond=s,distinct_formation_poles=30,dominant_index=peak,
                            dominant_energy=bracket(intervals[peak]),dominant_fusion_weight=round(float(weights[peak]),10),
                            parent_ground_herald_at_double=round(float(parent_modes[event["parent"]["labels"].index(6),0]**2),10),
                            energy_from_parent_ground=bracket((parent_intervals[0][0]-intervals[peak][1],
                                                               parent_intervals[0][1]-intervals[peak][0])),
                            cost_to_independent_daughters=bracket((free[0]-intervals[peak][1],free[1]-intervals[peak][0])),
                            adjacent_probability_at_peak=round(float(1-np.sum(modes[separable,peak]**2)),10),
                            work_means_phase_copied_even=list(map(str,(coherent_mean,which_way,even_mean))),
                            sub_separation_weight=round(float(sum(weights[i] for i in below)),10)))
    source=np.array(sources).T
    peaks=sorted(x["dominant_index"] for x in details)
    assert len(set(peaks))==3
    # Three complete time-bin phase filters, one on each source; tune only to its strongest model line.
    # For n unitary copies of a calibrated dwell delta every eigenmode has a Dirichlet filter.
    bins,delta=2**20,1/8
    filtered,acceptances=[],[]
    for row,v in zip(details,sources,strict=True):
        e=levels[row["dominant_index"]]
        arg=delta*(levels-e)/(2*np.pi)
        response=np.exp(-1j*np.pi*(bins-1)*arg)*np.sinc(bins*arg)/np.sinc(arg)
        acceptance=abs(response)**2
        p=(v@modes)**2
        row["resonant_pulse_acceptance"]=round(float(p@acceptance),10)
        row["filtered_dominant_fraction"]=round(float(p[row["dominant_index"]]/(p@acceptance)),10)
        filtered.append(modes@(response*(modes.T@v))/np.sqrt(p@acceptance))
        acceptances.append(acceptance)
    def endpoints(a,b):
        lo,hi=sorted((a,b))
        return [*range(lo,hi),*range(hi-2,lo-1,-1)]
    relocated=[]
    for a,b in permutations(range(3),2):
        # Exchange both occupied addresses with the corresponding destination
        # addresses. All other sites return to their original labels. No closing bond.
        word=endpoints(2*a,2*b)+endpoints(2*a+1,2*b+1)
        permutation=list(range(6))
        permutation[2*a],permutation[2*b]=2*b,2*a
        permutation[2*a+1],permutation[2*b+1]=2*b+1,2*a+1
        op=np.zeros((30,30))
        for k,(l,u) in enumerate(WORDS):
            code=6*l+u
            for edge in word:
                code=panel["transitions"][str(code)][edge]
            assert WORDS[index[code]]==(permutation[l],permutation[u])
            op[index[code],k]=1
        assert np.array_equal(op.T@op,np.eye(30)) and np.array_equal(op@source[:,a],source[:,b])
        moved=op@filtered[a]
        assert np.array_equal(op.T@moved,filtered[a])
        moved_weights=np.abs(modes.T@moved)**2
        restored_weights=np.abs(modes.T@(op.T@moved))**2
        relocated.append(dict(from_mark=2*a,to_mark=2*b,exchanges=word,
                              refilter_source_line=round(float(moved_weights@acceptances[a]),11),
                              refilter_destination_line=round(float(moved_weights@acceptances[b]),11),
                              inverse_refilter_source_line=round(float(restored_weights@acceptances[a]),13),
                              mean_meter_change=round(float(levels@(moved_weights-abs(modes.T@filtered[a])**2)),10)))
    reversed_all=nearest(intervals,range(30),lab,True)
    upper_references=[]
    me,mmu,_=map(float,MASSES)
    for i,j,k in reversed_all["overlaps"]:
        lo,mid,hi=levels[[i,j,k]]
        # External electron and muon values fix a new zero and unit for this diagnostic.
        upper=hi+(hi-mid)*me/(mmu-me)
        upper_references.append(dict(indices=[i,j,k],above_both_separation_thresholds=[
            h for h in (i,j,k) if intervals[h][0]>max(free[1],cut_ground[1])],
            fitted_upper_zero=round(upper,10),upper_zero_below_all_parents=bool(upper<parent_intervals[0][0]),
            implied_tau_MeV=round(float(me+(mmu-me)*(hi-lo)/(hi-mid)),8)))
    controls=[]
    for t in (np.pi/2,np.pi):
        amplitudes=source.T@(modes*np.exp(-1j*t*levels))@modes.T@source
        independent=source.T@expm(-1j*t*matrix/SCALE)@source
        assert np.max(abs(amplitudes-independent))<8e-13
        controls.append(dict(neutral_clock_return=round(float((1+np.cos(t))/2),12),
                             reformation_same_bond=np.round(np.abs(np.diag(amplitudes))**2,10).tolist()))
    return dict(winding=panel["turn"],source_bonds=details,field_energies_by_lower=list(map(str,electric)),
                joint_energy_enclosures=[bracket(x) for x in intervals],mode_count=len(levels),
                minimum_zero_adjacent_energy=bracket(cut_ground),below_separation=below,
                independent_free_daughters=bracket(free),below_free_daughters=below_free,
                parked_material_electric_only={"lowest_joint":str(electric_only),
                    "lowest_zero_adjacent":str(electric_only),"separation_margin":0},
                parent_energies=[bracket(x) for x in parent_intervals],all_parent_to_daughter_transfers=bracket(work_span),
                largest_over_smallest_release_upper=bracket((work_span[1]/work_span[0],work_span[1]/work_span[0]))[1],
                dominant_triplet_fraction=bracket(gap_fraction([intervals[k] for k in peaks])),
                all_below_separation_triplets=nearest(intervals,below,lab),
                all_formation_triplets=nearest(intervals,range(30),lab),
                all_positive_free_breakup_cost_triplets=nearest(intervals,below_free,lab,True),
                reversed_axis_all_lines=reversed_all,arbitrary_upper_reference=upper_references,
                clock_controls=controls,relocated_filtered_pair=relocated)


def ground_only(matrix):
    x=sp.Matrix(matrix.tolist()).charpoly().as_poly().sqf_part()
    brackets=x.intervals(eps=sp.Rational(1,10**9))
    low,high=brackets[0][0]
    assert len(brackets)==x.degree() and all(m==1 for _,m in brackets)
    return F(low)/SCALE,F(high)/SCALE


def main(collider):
    inputs=HERE/"sources.json"
    native=json.loads(subprocess.check_output(["node",str(HERE/"words.mjs"),str(inputs),str(collider)]))
    reference=native["panels"][0]
    for p in native["panels"]:
        for original,changed in zip(reference["fields_by_lower"],p["fields_by_lower"],strict=True):
            offsets=[F(y)-F(x) for x,y in zip(original,changed,strict=True)]
            assert offsets==[3*p["turn"]]*6+[0]*3
        assert p["transitions"]==reference["transitions"] and p["parent_transitions"]==reference["parent_transitions"]
    mass_intervals=[(m-e,m+e) for m,e in zip(MASSES,ERRORS,strict=True)]
    lab=gap_fraction(mass_intervals)
    return dict(release="20261203-electric-seams-v1",manifest_sha256=native["manifest_sha256"],
                native_kernel_sha256=native["kernel_sha256"],source_receipt_sha256=digest(inputs),
                laboratory_gap_fraction=bracket(lab),native_words_per_sector={"daughters":30,"parents":6},
                native_swaps_per_sector={"daughters":150,"parents":30},
                comparison=[measure(p,lab) for p in native["panels"]])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider",type=Path)
    print(json.dumps(main(parser.parse_args().collider.resolve()),indent=2,allow_nan=False))
