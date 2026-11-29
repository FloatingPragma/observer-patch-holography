"""Material-sector force, three-colour coincidence, and downstream neutral transfer."""
import itertools
import math

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta

from . import apparatus as a
from .timing import complete_draw
from ...observer_metrology.charge import balance
from ...row_09.__main__ import frame

FAMILY=65536
FAIL=.01/FAMILY
DIGITS=list(itertools.product(range(3),repeat=3))
PAIR=((0,1),(0,2),(1,2))


def one_sided_up(yes,total):
    if yes==total:return 1.
    return float(beta.ppf(1-FAIL,yes+1,total-yes))


def witness(counts):
    counts=np.asarray(counts)
    equal=[];upper=0.
    for b in counts:
        cells=[]
        for i,j in PAIR:
            m=int(sum(n for word,n in zip(DIGITS,b,strict=True) if word[i]==word[j]))
            cells.append(m);upper+=one_sided_up(m,int(b.sum()))
        equal.append(cells)
    return {"equal_by_base_and_pair":equal,"lower_determinant_fidelity_99":a.rd(max(0.,1-upper/3))}


def rotor_difference(word,host,pol):
    law=balance.impulse_law(word,host,"distributed")
    [(kick,weight)]=law.items()
    assert weight==1.
    bins=np.fft.fftfreq(balance.ROTOR)*balance.ROTOR
    p=balance.kick_probabilities(0,pol*kick)
    i=int(np.argmax(p))
    assert p[i]>1-1e-12
    return int(round(bins[i]))


def material_read(station,condition,ready,native,panel="joint terminal"):
    _,_,_,rays,gap=native
    rng=a.random(station,condition,panel)
    word=[int(v) for s in a.geometry()["initial_words"] for v in s]
    plus=word.copy();plus[7]=1
    impulses={}
    for pol in (-1,1):
        p=rotor_difference(word,[1,0,0],pol)
        q=rotor_difference(plus,[1,0,0],pol)
        ext=rotor_difference([0],[1,1,1],pol)
        neutral=rotor_difference([0],[0,0,0],pol)
        impulses[str(pol)]=[p,q,ext,neutral]
    pulse_gaps=output_energies(gap)
    summed=np.zeros((4,27),int)
    terminals={}
    for key,n in zip(ready["keys"],ready["first_hits_by_key"],strict=True):
        if n==0:continue
        bases=a.tomography(rays[key])
        occupancies=complete_draw(rng,n,[1]*8).reshape(4,2)
        counts=np.array([[complete_draw(rng,number,p) for number in pair]
                         for p,pair in zip(bases,occupancies,strict=True)])
        summed+=counts.sum(axis=1)
        energies=None
        if key!="bare":
            k,l=map(int,key)
            energies=[pulse_gaps[k],pulse_gaps[l]]
        terminals[key]={"joint_nuclear_tags_by_basis_field_orientation":counts.tolist(),
                        "C_and_B_axial_clock_gaps":energies}
    alln=sum(ready['first_hits_by_key'])
    spectators=[]
    if alln:
        ds=a.tomography(np.outer(a.D.ravel(),a.D.ravel()))
        for i in (0,1,3,4,5):
            sizes=complete_draw(rng,alln,[1]*4)
            bank=np.array([complete_draw(rng,int(m),p) for m,p in zip(sizes,ds,strict=True)])
            spectators.append({"face":i,"counts_by_basis":bank.tolist(),"witness":witness(bank)})
    return {"original_first_hits":alln,"three_slot_reference_words":["100","111","000"],
            "rotor_bins_by_field_orientation_parent_daughter_charged_neutral":impulses,
            "outgoing_neutral_present":ready["keys"]!=["bare"],
            "inferred_clock_by_fourier_ray":pulse_gaps,"terminals":terminals,
            "nuclear_witness":witness(summed) if alln else None,"spectator_readings":spectators}


def axes(ray):
    x=np.sqrt(2)*ray.real;y=np.sqrt(2)*ray.imag
    R=np.column_stack((x,y,np.cross(x,y)))
    np.testing.assert_allclose(R.T@R,a.I,atol=1e-12)
    assert np.linalg.det(R)>.99999999
    return R


def output_energies(gap):
    u=np.ones(3)/np.sqrt(3)
    R=Rotation.from_rotvec(u*gap).as_matrix()
    U=a.FOURIER.conj().T@R@a.FOURIER
    np.testing.assert_allclose(U,np.diag(np.diag(U)),atol=1e-13)
    return list(map(a.rd,-np.angle(np.diag(U))))


def downstream(station,cohort):
    """Actual postmeasurement ray from B at 19 on the ordered adjacent edge (19,18)."""
    law=a.law;edge=(7,6)
    assert (18,19) in a.carrier.federation(0).seams
    W=sum(law.seam_kraus(edge,math.sqrt(2.)))
    triad=frame(edge,0);energies=-np.angle(np.diag(triad.conj().T@W[:3,:3]@triad))
    rank=np.argsort(energies);m=triad[:,rank];energies=energies[rank]
    adapter=axes(m[:,2])@axes(a.FOURIER[:,1]).T
    adapted=adapter@a.FOURIER
    chart=np.abs(m.conj().T@adapted)**2
    np.testing.assert_allclose(chart,np.eye(3)[:,[1,2,0]],atol=1e-12)
    F=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    rng=a.random(station,"original outgoing neutral to fresh receiver")
    m=np.pad(m,((0,3),(0,0)))
    effects=[np.outer(x,x.conj()) for x in m.T]+[law.SECTORS[1]]
    out={}
    for key,n in zip(cohort["keys"],cohort["first_hits_by_key"],strict=True):
        l=int(key[1]);ray=np.pad(adapted[:,l],(0,3))
        v=np.kron(ray,m[:,1]);joint=np.outer(v,v.conj())
        assert abs(law.mismatch(np.outer(ray,ray.conj()),np.outer(m[:,1],m[:,1].conj()))-(0 if l==0 else 2))<2e-12
        probabilities=[]
        for sign in (1,-1):
            p=(np.eye(36)+sign*F)/2
            operators=law.pair_kraus(law.seam_kraus(edge,0. if sign==1 else math.sqrt(2.)))
            r=law.channel(operators,p@joint@p)
            probabilities.extend(law.probability(r,np.kron(g,h)) for g in effects for h in effects)
        bins=complete_draw(rng,n,probabilities).reshape(2,4,4)
        out[key]={"all_AB_source_receiver_level_bins":bins.tolist(),"initial_received":n,
                  "positive_received_source_axial":int(bins[:,1,2].sum()),
                  "negative_received_source_axial":int(bins[:,1,0].sum())}
    return {"original_nuclear_starts":a.SHOTS,"ready_clock_first_hits_by_key":cohort["first_hits_by_key"],
            "ready_clock_acquisition":cohort,"ordered_native_edge":[19,18],"native_level_order":["lower","axial","upper","other sector"],
            "native_angular_frequencies":list(map(a.rd,energies)),"proper_adapter_determinant":a.rd(np.linalg.det(adapter)),
            "by_actual_emitted_Fourier_key":out}
