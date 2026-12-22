"""Spectral responses of the catalogue's 110 and 100 three-triplet determinants."""
from functools import reduce
from itertools import combinations, product
import math

import numpy as np

from model.executable_model import carrier
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as catalogue

from .instrument import EDGES, READ_SHOTS, STATIONS, bank_counts, modes, num, rng

MODES = np.array(list(product(range(3),repeat=3)))
SIGNS = np.arange(-1,2)
KEY_WORDS = ((1,0,0),(0,1,0),(0,0,1))
HOLD = (1,2,4,7)


def selected_faces():
    faces = sorted(tuple(sorted(f)) for f in carrier.cell().faces())
    candidates = []
    for x,y in combinations(faces,2):
        if not set(x).intersection(y):
            links = sum(tuple(sorted((a,b))) in EDGES for a,b in product(x,y))
            candidates.append((-links,x,y))
    links,left,right=min(candidates)
    return left,right,-links


def fractions_for(facepair,labels):
    xs=[0.]*12
    for face,label in zip(facepair,labels,strict=True):
        xslice = [1/3]*3 if label == "V" else list(map(float,label))
        for i,x in zip(face,xslice,strict=True):
            xs[i]=x
    return xs


def element(spectrum,weights):
    lo = np.min(spectrum[weights>1e-13])
    weight = sum(weights[abs(spectrum-lo)<1e-10])
    return (-float(lo),float(weight),
            np.array([np.dot(weights,np.exp(1j*n*spectrum)) for n in HOLD]))


def composite_factors(turns,actual,labels,faces,control):
    basis,theta=[],[]
    for i,w in enumerate(actual):
        t,b=modes(turns[i,w])
        theta.append(t)
        basis.append(b)
    width,weight=0.,1.
    response=np.ones(len(HOLD),complex)
    d=catalogue.determinant()
    covered=set()
    for face,label in zip(faces,labels,strict=True):
        if label == "V":
            continue
        covered.update(face)
        b=reduce(np.kron,[basis[i] for i in face])
        prob = (abs(b.conj().T @ d)**2 if not control else
                (abs(b.T)**2 @ abs(d)**2))
        levels=(MODES-1) @ np.array([theta[i] for i in face])
        wgt,prob0,cor=element(levels,prob)
        width+=wgt
        weight*=prob0
        response*=cor
        # An independently applied chronological product checks the first
        # correlation without any mode-weight or edge-of-support assumption.
        native=reduce(np.kron,[turns[i,actual[i]] for i in face])
        direct=(np.vdot(d,native @ d) if not control else
                (np.diag(native) @ abs(d)**2))
        np.testing.assert_allclose(direct,cor[0],atol=3e-12)
    for i,t in enumerate(theta):
        if i in covered:
            continue
        wgt,prob0,cor=element(SIGNS*t,np.full(3,1/3))
        width+=wgt
        weight*=prob0
        response*=cor
    # The reference is one global uniform helicity-key word. Each site has
    # the very same sharp sector on both routes through its ordinary service.
    z={}
    for j,n in enumerate(HOLD):
        z[n]=response[j].conjugate()*np.exp(1j*n*sum(theta)*SIGNS)
    return width,weight,sum(theta),z


def actual_sectors(faces,labels,background):
    word=[0]*12
    for f,label in zip(faces,labels,strict=True):
        digits=next(background) if label=="V" else tuple(map(int,label))
        for i,b in zip(f,digits,strict=True):
            word[i]=b
    return word


def face_acquisition(apparatus):
    f,g,links=selected_faces()
    faces=(f,g)
    arms={"joined":(("110","100"),("V","V")),
          "separated":(("110","V"),("V","100"))}
    result={"faces":[list(f),list(g)],"cross_edges":links,"calendars":{}}
    for reverse,control in product((False,True),(False,True)):
        key=("descending" if reverse else "ascending")+("/dephased" if control else "/determinant")
        result["calendars"][key]={}
        for station in ("exact",*STATIONS):
            evidence={}
            for arm,boards in arms.items():
                cycles=[apparatus.cycle(fractions_for(faces,labels),station,"cell",i,reverse)
                        for i,labels in enumerate(boards)]
                by_word,raw,probabilities={},{},[]
                for a,b in product(range(3),repeat=2):
                    words=iter((KEY_WORDS[a],KEY_WORDS[b]))
                    parts=[]
                    for turns,labels in zip(cycles,boards,strict=True):
                        word=actual_sectors(faces,labels,words)
                        parts.append(composite_factors(turns,word,labels,faces,control))
                    w=sum(p[0] for p in parts)
                    pw=math.prod(p[1] for p in parts)
                    label=f"{a}{b}"
                    raw[label]={n:np.prod([p[3][n] for p in parts],axis=0) for n in HOLD}
                    by_word[label]={"resolved_lower_to_axial_width":num(w),
                                    "resolved_lower_weight":float(f"{pw:.9g}"),
                                    "sector_width":num(sum(p[2] for p in parts))}
                    probabilities.append(pw)
                arm_data={"by_reference_word_pair":by_word}
                if station != "exact":
                    arm_data["ramsey"]=bank_counts(("composite",key,station,arm),raw,HOLD)
                    sampler=rng("original ground survey",key,station,arm)
                    starts=sampler.multinomial(READ_SHOTS,np.full(9,1/9))
                    counts=sampler.binomial(starts,probabilities)
                    arm_data["modal_resolved_floor_bright_dark"]=np.stack((counts,starts-counts),axis=1).tolist()
                evidence[arm]=arm_data
            ws=[[v["resolved_lower_to_axial_width"] for v in evidence[a]["by_reference_word_pair"].values()]
                for a in arms]
            evidence["connected_resolved_width"]=num(max(ws[0])-max(ws[1]))
            result["calendars"][key][station]=evidence
    return result


def catalogue_witness(apparatus):
    """Run independent four-basis terminal tests on the actually released face preparations."""
    left,right,_=selected_faces()
    shots=32768
    out={}
    for station in STATIONS:
        labels=("110","100")
        transfers=apparatus.cycle(fractions_for((left,right),labels),station,"cell",0)
        records={}
        sampler=rng("terminal consensus",station)
        d=catalogue.determinant()
        for f,label in zip((left,right),labels,strict=True):
            native=reduce(np.kron,[transfers[i,int(bit)] for i,bit in zip(f,label,strict=True)])
            state=native @ d
            counts=[]
            for axis in catalogue.AXES:
                # The two readers can turn their terminal analysers by their
                # independently observed posting histories, as in the catalogue.
                analyzer=native @ reduce(np.kron,[axis]*3)
                p=abs(analyzer.conj().T @ state)**2
                counts.append(sampler.multinomial(shots,p/p.sum()).tolist())
            ref=sampler.multinomial(shots,[1/3]*3)
            # The sharp word is acquired on the very same release, all three
            # ordinary channel sector dispositions having probability one.
            records[label]={"terminal_sector":label,"analysis_basis_by_27_tags":counts,
                            "reference_count_100_010_001":ref.tolist(),
                            "unchanged_word_trials":shots}
        out[station]=records
    return out


def beta_daughter(apparatus,station):
    """Measure six released catalogue faces at the eight-to-nine mark daughter tag."""
    f,g,_=selected_faces()
    setups=(("110","110"),("100","100"),("100","100"))
    local=[]
    for board,labels in enumerate(setups):
        cycle=apparatus.cycle(fractions_for((f,g),labels),station,"cell",board)
        for face,label in zip((f,g),labels,strict=True):
            maps=[]
            for i,bit in zip(face,map(int,label),strict=True):
                # Each factor is the actual sharp-word branch of the complete
                # two-sector channel. Embed it back into all six output levels.
                u=np.zeros((6,6))
                u[:3,:3],u[3:,3:]=cycle[i]
                maps.append((u,bit))
            local.append(maps)
    totals=np.array([sum(i//3 for i in ids) for ids in product(range(6),repeat=3)])
    d=catalogue.determinant()
    out={}
    for n in (1,16,256):
        law_of_count=np.ones(1)
        for face in local:
            legs=[np.linalg.matrix_power(u,n)[:,3*b:3*b+3] for u,b in face]
            delivered=reduce(np.kron,legs) @ d
            bins=np.bincount(totals,weights=abs(delivered)**2,minlength=4)
            law_of_count=np.convolve(law_of_count,bins)
        np.testing.assert_allclose(sum(law_of_count),1,atol=4e-12)
        counts=rng("actual six-face mass census",station,n).multinomial(
            READ_SHOTS,law_of_count/law_of_count.sum())
        out[str(n)]={"nuclear_second_count_0_through_18":counts.tolist(),
                     "candidate_daughter_9":int(counts[9]),"enrolled_parent_8":int(counts[8])}
    return out
