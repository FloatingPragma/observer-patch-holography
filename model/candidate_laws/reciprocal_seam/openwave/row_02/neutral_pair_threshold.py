"""Test an opposite-charge threshold on the two registered v3 births and an added colour reference."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from ..row_01.regional_moments import calibrated_turns
from .herald import quiet_return, single_pair_laws

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "neutral-pair-threshold.json"
COLOUR = (1, 2, 3)
WEAK_NUMBER = (0, 0, 0, 0, 1, 1, 2)
REPEATS = 8192
SEED = 202612020231


def conjugate_channel(commands):
    colour, _ = oriented_cell_frames()
    axes = np.array(colour.evalf(), dtype=float).T
    axes /= np.linalg.norm(axes, axis=1)[:,None]
    wedge = np.zeros(27, complex)
    for order in permutations(range(3)):
        inversions = sum(i > j for n,i in enumerate(order) for j in order[n+1:])
        wedge[np.ravel_multi_index(order,(3,3,3))] = (-1)**inversions / sqrt(6)
    j_matrix = np.array([[0,1],[-1,0]])
    compound, errors = [], []
    for p,(x,y,z) in enumerate(axes):
        axis = axes[p]
        cross = np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        colour_projector = (np.eye(3)-np.outer(axis,axis)-1j*cross)/2
        for n,sign in enumerate((1,-1)):
            phase = np.exp(sign*1j*np.pi/6)
            turn = np.eye(3)+(phase-1)*colour_projector
            out = np.kron(turn,np.kron(turn,turn))@wedge
            weak = commands[2*p+n]
            conjugate = phase*weak
            errors.append(max(np.max(abs(out-phase*wedge)),
                              np.max(abs(j_matrix@weak.conj()@j_matrix.T-conjugate))))
            compound.append(conjugate)
    if max(errors)>1e-12:
        raise ValueError("Colour determinant and dual weak word disagree")
    return np.array(compound), float(max(errors))


def signed_read(commands, coeff, component, rng):
    y = (commands-commands.conj().transpose(0,2,1))/(2j)
    scores = y[:,component,component].real
    counts = rng.binomial(REPEATS,(1+scores)/2)
    estimate = coeff @ (2*counts/REPEATS-1)
    # Twelve reported local estimates (three per conditional arm, two births).
    radius = sqrt(2*(coeff@coeff)*log(2*12/0.01)/REPEATS)
    return {"signed_y_plus_counts":counts.tolist(),"estimated_Q_over_e":round(float(estimate),7),
            "expected_Q_over_e":round(float(coeff@scores),7),"joint_99pct_halfwidth":round(float(radius),7)}


def completion(stock, alpha):
    # One apparatus gap equals two original site half-units. Subtract the
    # energy of an equal number of vacancies in each spatial region.
    site = F((LOADS[stock]-1)**2-1,2)
    return site+alpha*WEAK_NUMBER[stock]+F(int(stock in COLOUR),2)


def study():
    core_path, tags_path, pulse_path = (HERE/"core-bookings.json", HERE/"herald.json",
                                          HERE.parent/"row_01/regional-moments.json")
    core=json.loads(core_path.read_text())
    tags=json.loads(tags_path.read_text())
    meter=json.loads(pulse_path.read_text())
    if tags["input_receipt_sha256"]!=sha256(core_path.read_bytes()).hexdigest() or tags["selected_births_and_quiet_contacts"]!=core["selected_pairs"]:
        raise ValueError("Release and herald populations mismatch")
    if quiet_return()!=47:
        raise ValueError("Original tagged stock fails the subsequent quiet return")
    commands,coeff,charge3=calibrated_turns()
    if list(charge3)!=meter["three_times_Q_over_e_vacancy_colours_upper_lower_double"]:
        raise ValueError("Detector calibration differs from registered regional charge")
    conjugate,error=conjugate_channel(commands)
    min_sites=[]
    for n in range(5):
        qplus=odd_weak=0
        for stocks in product(range(7),repeat=n):
            if sum(charge3[s] for s in stocks)==3:
                qplus+=1
                odd_weak+=sum(s in (WEAK_UP,WEAK_DOWN) for s in stocks)%2
        min_sites.append({"sites":n,"positive_unit_basis_words":qplus,
                          "positive_unit_basis_words_with_odd_weak_single_count":odd_weak})
    if next(a["sites"] for a in min_sites if a["positive_unit_basis_words_with_odd_weak_single_count"])!=4:
        raise ValueError("A smaller positive weak comparator is available")
    checked=0
    for left,right in product(range(7),repeat=2):
        for (_,_,a,b),amplitude in charged_write(left,right).items():
            if amplitude and (WEAK_NUMBER[a]+WEAK_NUMBER[b]!=WEAK_NUMBER[left]+WEAK_NUMBER[right]
                              or int(a in COLOUR)+int(b in COLOUR)!=int(left in COLOUR)+int(right in COLOUR)):
                raise ValueError("The native write violates a proposed conserved stock count")
        checked+=1
    rng=np.random.default_rng(SEED)
    births=[]
    for entry in core["selected_pairs"]:
        order=[DOUBLE if q==2 else VACANT for q in entry["formation_loads"]]
        formed=single_pair_laws(order)["formed"]
        if str(formed[0,1])!="1/2" or str(formed[1,0])!="1/2":
            raise ValueError("Conditional native formation outcomes differ")
        arms=[]
        for name,selected,partner in (("partner_upper",1,0),("partner_lower",0,1)):
            left=signed_read(commands,coeff,selected,rng)
            right=signed_read(conjugate,coeff,partner,rng)
            blank=signed_read(commands,coeff,partner,rng)
            expected=(-1,1,0) if selected else (0,0,-1)
            for score,target in zip((left,right,blank),expected,strict=True):
                if abs(score["expected_Q_over_e"]-target)>1e-7:
                    raise ValueError("Pulse readout disagrees with the independent charge benchmark")
            arms.append({"early_herald":name,"branch_probability":"1/2","candidate":left,
                         "partner_with_colour_reference":right,"partner_without_reference_control":blank})
        births.append({"candidate_and_partner":entry["endpoints"],"formation_loads":entry["formation_loads"],
                       "readings":arms})

    # Fit neither completion to the held-out signed vacancy transfer. Both reproduce
    # the original unmodified site gap, conservation constraints and equal tagged masses.
    predictions=[]
    for alpha in (F(3,2),F(5,2)):
        e=[completion(s,alpha) for s in range(7)]
        reference=e[DOUBLE]+sum(e[s] for s in COLOUR)
        minus,plus=e[WEAK_DOWN],e[WEAK_UP]+sum(e[s] for s in COLOUR)
        output=minus+plus
        if min(e)<0 or minus!=plus or reference-output!=1:
            raise ValueError("Completion fails balanced positive gap or equal endpoint energies")
        predictions.append({"weak_constituent_offset_in_gaps":str(alpha),"vacuum_referenced_stock_energies":list(map(str,e)),
            "charged_endpoint":str(minus),"oppositely_charged_region":str(plus),
            "prepared_neutral_reference":str(reference),"neutral_two_region_output_above_five_vacancies":str(output),
            "work_delivered_on_formation_from_actual_reference":str(reference-output),
            "reverse_transfer_cost_on_success":str(reference-output)})
    # New outcome held out from the construction of the completions: archived site
    # experiment transfers the charge to a different vacant peer under signed biases.
    transfer_path=HERE/"transfer-weight.json"
    transfer=json.loads(transfer_path.read_text())
    if [transfer["candidate"],transfer["partner"]]!=births[0]["candidate_and_partner"]:
        raise ValueError("Withheld work meter is on a different tagged stock")
    held=[]
    classes={"charged":WEAK_DOWN,"neutral":WEAK_UP,"empty":VACANT}
    for item in transfer["results"]:
        if item["meter"]!="site":
            continue
        stock=classes[item["final_receiver"]]
        bias=F(item["destination_lower_bias_half_units"],2)
        gains=[]
        for alpha in (F(3,2),F(5,2)):
            start=completion(stock,alpha)+completion(VACANT,alpha)
            stop=completion(VACANT,alpha)+completion(stock,alpha)+(bias if stock==WEAK_DOWN else 0)
            gains.append(start-stop)
        actual=F(item["weight_gain_half_units"],2)
        if gains!=[actual,actual] or bool(item["secondary_load_click"])!=(actual==1):
            raise ValueError("A withheld storage or secondary-load reading distinguishes the completions")
        held.append({"stock":item["final_receiver"],"bias_in_gaps":str(bias),
                     "recorded_weight_gain_in_gaps":str(actual),"secondary_load_click":item["secondary_load_click"],
                     "two_predictions":list(map(str,gains))})
    return {"law":"Reciprocal Seam v3","seed":SEED,"trials_per_signed_word":REPEATS,
            "inputs_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in (core_path,tags_path,pulse_path,transfer_path)},
            "scope":"Two registered Level 202 births. The original sharp contacts are archived. The early herald, independent signed Y comparisons and three-colour determinant reference are instruments on matched copies. No positive composite is identified in the original release.",
            "three_times_stock_charge":charge3,"charge_order_search":min_sites,
            "signed_port_words_tested":len(commands),"determinant_and_dual_action_below_tolerance":bool(error < 1e-12),"operator_tolerance":1e-12,
            "native_repair_columns_with_weak_and_colour_count_conservation":checked,"births":births,
            "work_completions_in_apparatus_gaps":predictions,"withheld_work_receiver":transfer["vacant_receiver"],
            "withheld_storage_comparisons":held,
            "weak_constituents_five_vacancy_blank_vs_loaded_reference_and_output":[0,2,2]}


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    result=study()
    if args.verify:
        if result!=json.loads(OUTPUT.read_text()):
            raise SystemExit("Neutral-pair charge and work receipt differs")
        print("Verified both birth populations, the dual-charge panels and all held-out work readings.")
    else:
        OUTPUT.write_text(json.dumps(result,indent=2)+"\n")
    print(result["work_completions_in_apparatus_gaps"])
