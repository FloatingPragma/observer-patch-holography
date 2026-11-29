"""Face-pair return amplitudes, independently read shape, and first-exit survival."""
from functools import cache
from hashlib import sha256
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import determinant
from ..clock_readout import angle_read, material_hand, run_cli, signed_error
from ..row_02.acquisition import histogram
from ..row_29.__main__ import TRIPLES, booking

SEEDS, STOPS, SHOTS, COMPARISONS = (731161,731162), (0,1,3,9), 2**22, 8192
EDGES = tuple(sorted(law.LABELLING))
CROSS_ANGLE = law.THETA
DET = determinant()
DIGITS = np.array(list(np.ndindex(*(2,)*6)))
MASKS = np.arange(2**12)
GEOM = law.port_vectors()[0] / np.linalg.norm(law.port_vectors()[0][0] - law.port_vectors()[0][1])


def arrangements():
    original = sphere.first_word(json.loads(sphere.EXCERPT.read_bytes()))
    faces, _ = sphere.selected_sites(original)
    source = {"n":faces["1"],"p":faces["2"]}
    rows = []
    for pair in ("nn","pn","pp"):
        left,right = source[pair[0]],source[pair[1]]
        images = {tuple(g[i] for i in right) for g in rotations()}
        images = [f for f in images if set(f).isdisjoint(left)]
        def distance(f):
            return round(float(np.linalg.norm(GEOM[list(f)].mean(axis=0)-GEOM[list(left)].mean(axis=0))),12)
        for label, d in (("near",min(map(distance,images))),("far",max(map(distance,images)))):
            face = min(f for f in images if distance(f)==d)
            rows.append((pair+"_"+label,tuple(left)+face,tuple(original[i] for i in (*left,*right))))
    return rows


def multipoles(banks, sites):
    pos = GEOM[list(sites)]
    relative = pos - pos.mean(axis=0)
    axis = pos[3:].mean(axis=0)-pos[:3].mean(axis=0)
    axis /= np.linalg.norm(axis)
    transverse = np.cross(axis,np.eye(3)[np.argmin(abs(axis))])
    transverse /= np.linalg.norm(transverse)
    reads = {}
    for name,d in (("face_axis",axis),("transverse",transverse)):
        coefficients = 3*(relative@d)**2 - np.sum(relative**2,axis=1)
        all_values = (DIGITS - 1/3) @ coefficients
        estimate = float(np.asarray(banks) @ all_values / SHOTS)
        error = float(np.ptp(all_values))*signed_error(SHOTS,COMPARISONS)/2
        reads[name] = [estimate-error,estimate+error]
    return reads


def swap_map(a,b):
    different = ((MASKS>>a) ^ (MASKS>>b)) & 1
    return MASKS ^ (different*((1<<a)|(1<<b)))


def escape_records(sites, word, native_masks, rng):
    start = sum(bit<<p for bit,p in zip(word,sites,strict=True))
    region = sum(1<<i for i in sites)
    outside = (MASKS & ~region) != 0
    classical = np.zeros(len(MASKS))
    classical[start] = 1.
    still_inside = classical.copy()
    swaps = [swap_map(a,b) for a,b in EDGES]
    rows = {}
    for n in range(STOPS[-1]+1):
        if n in STOPS:
            reads = {}
            for k,p in (("native_outside",float(outside[native_masks[str(n)]])),("exchange_outside",classical[outside].sum()),
                        ("exchange_ever_outside",1-still_inside.sum())):
                bank = histogram(rng,[1-p,p],SHOTS)["draws"]
                radius = signed_error(SHOTS,COMPARISONS)/2
                est = bank[1]/SHOTS
                reads[k]={"inside_or_outside":bank,"outside_99":[max(0.,est-radius),min(1.,est+radius)]}
            rows[str(n)]=reads
        if n < STOPS[-1]:
            for permutation in swaps:
                classical = .75*classical + .25*classical[permutation]
                still_inside = .75*still_inside + .25*still_inside[permutation]
                still_inside[outside] = 0
    return rows


def overlap_bank(z,rng):
    bank = {q:histogram(rng,[(1+t)/2,(1-t)/2,0],SHOTS)["draws"]
            for q,t in (("X",z.real),("Y",z.imag))}
    estimate = complex(*((b[0]-b[1])/SHOTS for b in bank.values()))
    return bank,estimate


def turn_site(state,turn,site):
    return np.moveaxis(np.tensordot(turn,state,axes=(1,site)),0,site)


@cache
def turn(edge,sector,active):
    m=law.seam_kraus(edge,math.sqrt(2) if active else 0)[sector]
    return m[3*sector:3*(sector+1),3*sector:3*(sector+1)]


def sector_outputs(kraus):
    """Read the complete output sector from the channel on any sharp input triplet."""
    targets = []
    for source in (0,1):
        block = slice(3*source,3*source+3)
        probabilities = []
        for projector in law.SECTORS:
            effect = sum(v.conj().T @ projector @ v for v in kraus)[block,block]
            p = np.trace(effect).real/3
            if not np.allclose(effect, p*np.eye(3), atol=2e-15, rtol=0):
                raise ValueError("sector read depends on unresolved colour within the source block")
            probabilities.append(p)
        target = int(np.argmax(probabilities))
        if not np.allclose(probabilities, np.eye(2)[target], atol=2e-15, rtol=0):
            raise ValueError("this sharp-sector release requires deterministic endpoint records")
        targets.append(target)
    return tuple(targets)


@cache
def committed_outputs(edge,active):
    return sector_outputs(law.seam_kraus(edge,math.sqrt(2) if active else 0))


def acquisition(sites, word, rng):
    sectors=np.zeros(12,dtype=int)
    sectors[list(sites)]=word
    local_turns=[np.eye(3) for _ in sites]
    launch=np.kron(DET,DET).reshape((3,)*6)
    joined=launch.copy()
    inside={p:i for i,p in enumerate(sites)}
    bridges=[e for e in EDGES if e[0] in inside and e[1] in inside and (inside[e[0]]<3)!=(inside[e[1]]<3)]
    sector_bank=histogram(rng,np.all(DIGITS==word,axis=1).astype(float),SHOTS)["draws"]
    controls, tape, panels, native_masks = 0, [], {}, {}
    for n in range(STOPS[-1]+1):
        if n in STOPS:
            native_masks[str(n)] = sum(int(s)<<p for p,s in enumerate(sectors))
            terminal_word = sectors[list(sites)]
            output={}
            fragment_reads=[]
            for label,matrices in (("left",local_turns[:3]),("right",local_turns[3:])):
                u=np.kron(matrices[0],np.kron(matrices[1],matrices[2]))
                bank,est=overlap_bank(np.vdot(DET,u@DET),rng)
                output[label]=bank
                fragment_reads.append(est)
            predicted=fragment_reads[0]*fragment_reads[1]
            z=np.vdot(launch,joined)
            eps=math.sqrt(2)*signed_error(SHOTS,COMPARISONS)
            enclosure=3*eps+eps**2
            for label,comp in (("native",z),("added_contact",z*np.exp(1j*controls*CROSS_ANGLE))):
                bank,est=overlap_bank(comp,rng)
                residual=abs(est-predicted)
                output[label]={"banks":bank,"product_difference_interval":[max(0.,residual-enclosure),residual+enclosure]}
            if output["native"]["product_difference_interval"][0]>0:
                raise ArithmeticError("the compound disagrees with its two independent fragment receivers")
            output["six_sector_counts"]=histogram(rng,np.all(DIGITS==terminal_word,axis=1).astype(float),SHOTS)["draws"]
            output["shape_moments_99"]=multipoles(output["six_sector_counts"],sites)
            output["added_contacts"]=controls
            panels[str(n)]=output
        if n==STOPS[-1]:break
        sweep=[]
        for e in EDGES:
            i,j=e
            prob,_=booking(law.SECTORS[sectors[i]]/3, law.SECTORS[sectors[j]]/3)
            code=int(rng.choice(len(prob),p=prob))
            a,b,ab=TRIPLES[code]
            active=a+b-2*ab>0
            sweep.append(code)
            observed_tags = committed_outputs(e,active)
            for p in e:
                if p in inside:
                    k=inside[p]
                    u=turn(e,int(sectors[p]),active)
                    local_turns[k]=u@local_turns[k]
                    joined=turn_site(joined,u,k)
                sectors[p] = observed_tags[sectors[p]]
        controls+=bool(bridges)
        tape.append(sweep)
    return {"sites":sites,"resident_word":word,"interfragment_seams":bridges,"source_sector_counts":sector_bank,
            "swaps":tape,"readers":panels,"escape":escape_records(sites,word,native_masks,rng)}


def run():
    """Verify predicted fragment return and measure quadrupoles and escape at two separations."""
    labs,summary=[],[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        bank=overlap_records(law.SECTORS[0]/3,law.SECTORS[1]/3,rng,SHOTS)
        s=math.sqrt(bank["phi_estimate"])
        clocks={}
        for t in STOPS[1:]:
            read=material_hand((0,1),1,s,t,rng,SHOTS)
            clocks[str(t)]={"banks":read,"phase_99":angle_read(read,COMPARISONS)}
        rows={label:acquisition(sites,word,rng) for label,sites,word in arrangements()}
        out={k:{"sites":v["sites"],"bridges":len(v["interfragment_seams"]),
                "nine_sweeps":v["escape"]["9"], "quadrupole":v["readers"]["0"]["shape_moments_99"],
                "held_returns":sum(x["native"]["product_difference_interval"][0]==0 for j,x in v["readers"].items() if j!="0"),
                "changed_resolved":sum(x["added_contact"]["product_difference_interval"][0]>0 for x in v["readers"].values())}
             for k,v in rows.items()}
        labs.append({"seed":seed,"clock_booking":bank,"clock":clocks,"preparations":rows})
        summary.append({"seed":seed,"results":out})
    return {"schema":"mv.openwave.16.two_fragments.v1","source_sha256":sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
            "shots":SHOTS,"edges":EDGES,"booking_word_order":TRIPLES,"summary":summary,"labs":labs}


if __name__=="__main__":
    run_cli(__file__,run)
