"""Rebuild the archived fresh-source, fragment and spectator count banks."""
import argparse
from fractions import Fraction
from itertools import pairwise, product
import json
import math
from pathlib import Path

import numpy as np
from model.executable_model import carrier
from ..daughter_spectroscopy.instrument import formation
from ..daughter_spectroscopy.inventory import gather
from .instrument import isotope_controls, levels, route_tables, selected, transfer_and_interference


HERE=Path(__file__).resolve().parent
STARTS=2**25
SEEDS=(173101,173117)


def rounded(values):
    return [round(float(x),12)+0. for x in values]


def draw(rng,size,probabilities):
    p=np.maximum(np.asarray(probabilities,float),0.)
    assert abs(sum(p)-1)<1e-10
    return rng.multinomial(int(size),p/sum(p)).tolist()


def source_bank(rng,pair_source,which,six):
    if which=="pair":
        _,refusals,bins=pair_source
        raw=draw(rng,STARTS,[*refusals,*bins])
        return {"first_native_refusals_then_selected_other_close_other_far":raw},raw[len(refusals)]
    if which=="older_six":
        raw=draw(rng,STARTS,[*[Fraction(x) for x in six["first_refusal_in_order"]],
                              Fraction(six["admission"]),Fraction(six["other_survivors"])])
        return {"first_36_refusals_then_selected_and_other":raw},raw[-2]
    return {"prepared_separated_known_stocks":STARTS},STARTS


def stages(rng,number,edges,actual):
    rows=[]
    for a,b in edges:
        counts=draw(rng,number,actual[(a,b)])
        rows.append({"edge":[a,b],"negative_stop_positive_stay_positive_arrival":counts})
        number=counts[-1]
    return rows,number


def run(fresh=False):
    basis,clock=levels()
    pair_source=formation()
    six=gather(6)
    near,far,paths,apart=route_tables()
    ingress=[(p[1],p[0]) for p in paths]
    egress=[edge for p in paths for edge in pairwise(p)]
    plans={
        "pair_joined":("pair",[],[]),
        "pair_cell_fragments":("pair",[],list(pairwise(near))),
        "pair_cell_reassociation":("pair",[],list(pairwise(near))+list(pairwise(near[::-1]))),
        "pair_federation_fragments":("pair",[],list(pairwise(far))),
        "lower_pair_compact":("floor",[(near[1],near[0])],[]),
        "lower_pair_dissociated":("floor",[(near[1],near[0])],list(pairwise(near))),
        "four_core_plus_two":("fresh",ingress,egress),
        "older_six_first_triplet":("older_six",[],egress),
    }
    edges={e for _,a,b in plans.values() for e in a+b}
    actual={}
    err=0.
    for edge in edges:
        p,residual=selected(edge,basis,fresh)
        actual[edge]=p
        err=max(err,residual)
    if err>1e-12 or min(p[2] for p in actual.values())<.24999999:
        raise ValueError("retained positive arrival does not transport the measured register and its spectator")
    assert all(abs(p[0]-.5)<2e-14 and abs(p[1]-.25)<2e-14 for p in actual.values())
    # All possible independent one-shot like signs are admitted on a live positive.
    clips={f"{a},{b}":min(2,max(0,a+b-2)) for a,b in product((-1,1),repeat=2)}
    assert set(clips.values())=={0}
    _,parity,energies=transfer_and_interference(tuple(near[:2]),basis)
    _,floor_parity,floor_energies=transfer_and_interference(tuple(near[:2]),basis,lower_pair=True)
    _,dephased,_=transfer_and_interference(tuple(near[:2]),basis,True)
    species_cases,worst,incidence=isotope_controls(carrier.federation(2))
    controls={"fresh_delivered_outcomes":rounded(selected(tuple(near[:2]),basis,True)[0]),
              "unread_vs_dephased_conditional_equal_X_parity":rounded((parity,dephased)),
              "tag_exchange_bins_plus_other_plus_daughter_minus_other_minus_daughter":{k:rounded(v) for k,v in species_cases.items()},
              "sampled_oriented_local_incidence_types":incidence,"largest_total_tag_commutator":worst}
    result={"original_starts_per_independent_terminal_setting":STARTS,"seeds":list(SEEDS),
            "paths":{"one_cell_original_pair":near,"320_cell_original_pair":far,"six_stock_two_routes":paths,
                     "fixed_core":[6,7,10,11],"terminal_fragment_to_fragment_graph_distance":apart},
            "positive_booking_for_each_aa_bb":clips,"matrix_unit_residual":float(f"{err:.3g}"),
            "route_instrument_per_original_offer":[.5,.25,.25],
            "earlier_six_all_first_triplet_source":six,"controls":controls,
            "theory":{},"stations":{}}
    admission={"pair":Fraction(1,384),"floor":Fraction(1),"fresh":Fraction(1),"older_six":Fraction(six["admission"])}
    for key,(kind,assem,route) in plans.items():
        start=admission[kind]*Fraction(1,4)**len(assem)
        end=start*Fraction(1,4)**len(route)
        result["theory"][key]={"compact_per_original":str(start),"finished_per_original":str(end),
                                "expected_finished_per_bank":float(end*STARTS)}
    # The usual estimate uses independent aa, bb and ab. Here the public probe is
    # genuinely separate from a subsequently retained SWAP on the travelling stock.
    # Both the old and lower-edge emitters have a hot marginal orthogonal to the cold.
    pilot_idle=[]
    for upper_fraction in (0.,.5,1.):
        pure_hot=(1-upper_fraction)**2+upper_fraction**2
        pilot={(a,c):((1+a*pure_hot)/2)/2 for a,c in product((-1,1),repeat=2)}
        pilot_idle.append(sum(v for (a,c),v in pilot.items() if min(2,max(0,a+1-2*c))==0))
    np.testing.assert_allclose(pilot_idle,[.5]*3)
    result["independent_pilot"]={"one_shot_idle_lower_mixed_upper":rounded(pilot_idle),
        "aggregate_outcome_order":["pilot active stop","pilot idle live negative","pilot idle live positive stays","pilot idle live positive arrives"],
        "native_lower_pair_compact_and_two_transfers_per_original":"1/512",
        "independent_mean_finite_idle_gate_weight":0,
        "lower_pair_mean_contrast":float(np.sqrt(2))}
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        station={}
        for key,(kind,assembly,route) in plans.items():
            source,n=source_bank(rng,pair_source,kind,six)
            ab,compact=stages(rng,n,assembly,actual)
            rel,finished=stages(rng,compact,route,actual)
            box={"source":source,"inward":ab,"outward_or_return":rel,"number_compact":compact,"number_finished":finished}
            expected=float(Fraction(result["theory"][key]["finished_per_original"]))*STARTS
            # Conservatively flag large drifts even on sparse and dark routes.
            assert abs(finished-expected)<7*math.sqrt(1+expected)
            if kind in ("pair","floor"):
                # X, Y, parity and census represent independent measurements on
                # four new cohorts. Realize fresh formation and routing for each.
                reads={}
                for name in ("X","Y","daughter_arrival_X_equal_different","two_three_four_energy_units"):
                    if name=="X":
                        row,sz=box,finished
                    else:
                        sb,sn=source_bank(rng,pair_source,kind,six)
                        aa,cn=stages(rng,sn,assembly,actual)
                        rr,sz=stages(rng,cn,route,actual)
                        row={"source":sb,"inward":aa,"outward_or_return":rr,"number_compact":cn,"number_finished":sz}
                    if name in ("X","Y"):
                        phase=clock[1]*(clock[1] if kind=="floor" else clock[2])
                        val=phase.real if name=="X" else phase.imag
                        counts=draw(rng,sz,[(1+val)/2,(1-val)/2])
                    elif name=="daughter_arrival_X_equal_different":
                        same=floor_parity if kind=="floor" else parity
                        counts=draw(rng,sz,[same,1-same])
                    else:
                        counts=draw(rng,sz,floor_energies if kind=="floor" else energies)
                    reads[name]={"starts_and_route":row,"outcomes":counts}
                station[key]=reads
            else:
                # Exact spectroscopy on these distinct occupied stocks is an
                # additive census. The four labelled core stocks are spectators.
                box["terminal_census_four_core_two_outside"]=[finished,0] if route else [0,finished]
                station[key]=box
        station["control_banks"]={
            "colour_read_X_equal_different":draw(rng,65536,[dephased,1-dephased]),
            "tag_exchange":{k:draw(rng,65536,v) for k,v in species_cases.items()}}
        independent=[]
        entering=STARTS
        for edge in [(near[1],near[0]),*pairwise(near)]:
            n=draw(rng,entering,[1-pilot_idle[0],*[pilot_idle[0]*p for p in actual[edge]]])
            independent.append({"edge":list(edge),"outcomes":n})
            entering=n[-1]
        station["independent_pilot_lower_pair"]={"full_route":independent,
            "joint_original_starts_ending_at_lower_edge":entering,
            "changed_census_counts":[entering,0]}
        waiting={}
        for setting,probs in species_cases.items():
            for period in (1,2):
                live=65536
                first=[]
                for tick in range(1,17):
                    gain=0
                    if tick%period==0:
                        observed=draw(rng,live,probs)
                        gain=observed[1]+observed[3]
                    first.append(gain)
                    live-=gain
                waiting[f"{setting}; offers every {period} tick(s)"]={
                    "first_daughter_Z3_per_reference_tick":first,"surviving_Z2":live}
                assert live+sum(first)==65536
        station["beta_dictionary_wait"]=waiting
        result["stations"][str(seed)]=station
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    g=ap.add_mutually_exclusive_group()
    g.add_argument("--write",action="store_true")
    g.add_argument("--mutate",action="store_true",help="substitute fresh ab loans for the delivered cross contact")
    args=ap.parse_args()
    try:
        receipt=run(args.mutate)
    except ValueError as error:
        raise SystemExit(str(error)) from error
    contents=json.dumps(receipt,indent=2,ensure_ascii=False)+"\n"
    target=HERE/"results.json"
    if args.write:
        target.write_text(contents)
    elif target.read_text()!=contents:
        raise SystemExit("the deposited counts or model calculations differ")
    else:
        print("All original starts, spectral returns, six-stock pathways and isotope-tag controls reproduce.")
