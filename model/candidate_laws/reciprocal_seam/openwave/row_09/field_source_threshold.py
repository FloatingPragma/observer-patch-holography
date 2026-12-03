"""Read a calibrated single-face Maxwell reservoir through the matched neutral/vacancy challenge."""
import argparse
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_UP, WEAK_DOWN

HERE = Path(__file__).resolve().parent
CAMERA = HERE.parents[5] / 'large-defect-collider/docs/LSS/data/player-electric/row9.json'
H = F(1,3)


def closed_loop(nodes):
    return list(pairwise([*nodes,nodes[0]]))


def optics(field, edges, loop, magnetic):
    electric = [F(field.read(*seam),3) for seam in edges]
    curl = sum(F(field.read(*seam),3) for seam in closed_loop(loop))
    return (sum(v*v for v in electric) + magnetic*(magnetic-H*curl))/2


def pulse(field, edges, loop, magnetic):
    # Each rim seam is incident on this one active face in the commission.
    before = [F(field.read(*edge),3) for edge in closed_loop(loop)]
    energy = optics(field,edges,loop,magnetic)
    field.step(H)
    after = [F(field.read(*edge),3) for edge in closed_loop(loop)]
    next_b = magnetic-H*sum(before)
    assert all((b-a)/H==next_b for a,b in zip(before,after))
    assert energy==optics(field,edges,loop,next_b)
    return next_b


def study():
    receipt = json.loads((HERE/'shard-receiver.json').read_bytes())
    data = CAMERA.read_bytes()
    assert sha256(data).hexdigest()==receipt['camera_sha256']
    nodes = {row[0]: row for row in json.loads(data)['nodes']}
    source,partner,neutral,receiver,probe = receipt['read']['matched']['offsets']
    assert source==neutral
    loop = [probe,receiver,source,partner,1569405417,1569405419]
    # Balance the two charged sources with two distinct prepared chains of
    # three colour standards outside the loop, on reciprocal archived wires.
    references = []
    used = set(loop)
    for site in [partner,probe]:
        chain = [site]
        for _ in range(3):
            following = min(x for x in nodes[chain[-1]][4] if x in nodes and x not in used)
            chain.append(following)
            used.add(following)
        references.append(chain)
    edges = closed_loop(loop) + [e for path in references for e in pairwise(path)]
    for a,b in edges:
        s = nodes[a][4].index(b)
        assert nodes[b][4][nodes[a][5][s]]==a
    def experiment(f, booked):
        initial = {edge:3*f for edge in closed_loop(loop)}  # each oriented edge carries f whole units
        initial[source,partner] -= 3  # move the initial negative charge from the partner to the donor
        matter = {s:VACANT for s in used}
        matter[source] = matter[probe] = DOUBLE
        for path in references:
            for i,(a,b) in enumerate(pairwise(path)):
                initial[a,b] = -3+i
                matter[b] = i+1
        field = ElectricField(edges,initial,faces=[loop])
        def gauss():
            assert all(field.enclosed([s])==CHARGE_THIRDS[stock] for s,stock in matter.items())
        def apply(a,b,term):
            field.apply_term(a,b,term)
            matter[a],matter[b] = term.left,term.right
            gauss()
        gauss()
        matching = [t for t in repair_terms(DOUBLE,VACANT,field.read(source,partner)) if t.left==WEAK_UP]
        assert len(matching)==2 and all(t.right==WEAK_DOWN and t.flux==3*f for t in matching)
        apply(source,partner,matching[0])  # two indistinguishable collar coins for this sharp source branch
        if booked:
            apply(source,receiver,swap_term(matter[source],matter[receiver],field.read(source,receiver)))
        else:
            apply(source,receiver,repair_terms(matter[source],matter[receiver],field.read(source,receiver))[0])
        magnetic = pulse(field,edges,loop,0)
        before = optics(field,edges,loop,magnetic)
        assert before == F(14,9) + 3*f*f
        # The backgrounds are identical at every electric seam and the measurement is unconditional on the read.
        entry = field.read(probe,receiver)
        outcomes = defaultdict(F)
        for t in repair_terms(matter[probe],matter[receiver],entry):
            branch = deepcopy(field)
            branch.apply_term(probe,receiver,t)
            assert branch.enclosed([probe])==CHARGE_THIRDS[t.left] and branch.enclosed([receiver])==CHARGE_THIRDS[t.right]
            change = optics(branch,edges,loop,magnetic) - before
            outcomes[change] += F(t.amplitude*t.amplitude)
        return before, outcomes

    arms = []
    for f in [-1,0,1]:
        blank_e,blank = experiment(f,False)
        tag_e,tag = experiment(f,True)
        assert tag_e==blank_e and tag=={F(0):F(1)}
        charged_change = F(1,2)+2*F(f,3)
        assert blank=={F(0):F(1,2),charged_change:F(1,2)}
        # A genuinely field-only source has initially vacant matter, no tips or
        # charges. Service the whole face before both ordinary and booked passes.
        pure = ElectricField(closed_loop(loop),{edge:3*f for edge in closed_loop(loop)},faces=[loop])
        pure_b = F(0)
        for _ in range(3):
            pure_b = pulse(pure,closed_loop(loop),loop,pure_b)
            for a,b in closed_loop(loop):
                for t in [*repair_terms(VACANT,VACANT,pure.read(a,b)),swap_term(VACANT,VACANT,pure.read(a,b))]:
                    assert t.left==t.right==VACANT and t.flux==pure.read(a,b)
                    pure.apply_term(a,b,t)
        assert optics(pure,closed_loop(loop),loop,pure_b)==3*f*f
        arms.append({'initial_loop_flux_e':f,'field_only_energy':str(3*f*f),
                     'field_only_created_material':0,'complete_probe_input_field_energy':str(tag_e),
                     'neutral_probe_field_change':{'0':'1'},'vacant_probe_field_change':{str(k):str(v) for k,v in blank.items()},
                     'vacant_probe_mean_change':str(charged_change/2)})
    return {'run':receipt['run'],'camera_sha256':receipt['camera_sha256'],'matched_source_offsets':[source,partner,receiver,probe],
            'loop':loop,'balanced_reference_chains':references,'h':str(H),'energy_unit':'native squared-field action unit',
            'selection':'fresh controlled single-face comparison, conditioned on the measured neutral orientation; all subsequent sharp detection terms retained',
            'arms':arms}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify',action='store_true')
    opts=ap.parse_args()
    result=study()
    if opts.verify:
        assert json.loads(json.dumps(result))==json.loads((HERE/'field-source-threshold.json').read_bytes())
        print('Verified the balanced Level 202 route, both signed field preparations, probe work distributions and pure-field controls.')
    else:
        print(json.dumps(result,indent=2))
