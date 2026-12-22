"""Observer counts for a monitored parent, its daughter, and the emitted receiver."""
import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from .instrument import commissioned, direct_history, formation, pulse_read, ramsey_records, source_effects
from .inventory import growth

HERE = Path(__file__).resolve().parent
SHOTS = 524288
SEEDS = (171917,171959)
EPS = math.sqrt(math.log(2*1024/.01)/(2*SHOTS))
WAITS = (2,3,5,8,12)


def rounded(x):
    return round(float(x),12)+0.


def numbers(values):
    return [rounded(x) for x in values]


def draw(rng, p):
    weights=np.asarray(p,dtype=float)
    assert min(weights)>-1e-13 and abs(sum(weights)-1)<1e-11
    weights=np.maximum(weights,0)
    return rng.multinomial(SHOTS, weights/sum(weights)).tolist()


def fringe(rng, coefficient, selection):
    """Two three-bin instruments: path +, path − and the unselected starts."""
    raw=[]
    for value in (coefficient.real,coefficient.imag):
        raw.append(draw(rng,[(selection+value)/2,(selection-value)/2,1-selection]))
    observed=complex(*[(c[0]-c[1])/SHOTS for c in raw])
    # Each raw frequency has error ≤ EPS simultaneously. These are joint
    # differences; normalization by a noisy small herald is unnecessary.
    radius=2*math.sqrt(2)*EPS
    assert abs(observed)>radius
    phase=np.angle(observed)
    error=math.asin(radius/abs(observed))
    return {"xy_counts":raw,"phase":rounded(phase),"phase_interval":numbers([phase-error,phase+error])}


def survival_bank(rng, direct):
    # The one-contact calibration has a directly prepared hot r and a fresh g.
    hits, survival, gains, _=direct
    cal=draw(rng,[gains[1],1-gains[1]])
    lo=max(0,cal[0]/SHOTS-EPS)
    hi=min(1,cal[0]/SHOTS+EPS)
    stops={}
    for t in WAITS:
        outcomes=[hits[:t,1,2].sum(),hits[:t,2,1].sum(),survival[t-1]]
        counts=draw(rng,outcomes)
        observed=counts[-1]/SHOTS
        forecast=[(1-hi)**t,(1-lo)**t]
        assert forecast[0]-EPS<=observed<=forecast[1]+EPS
        stops[str(t)]={"daughter_r_emit_b__daughter_b_emit_r__surviving":counts,
                        "forecast_from_one_contact":numbers(forecast),
                        "observed_survival_interval":numbers([max(0,observed-EPS),min(1,observed+EPS)])}
    return {"one_contact_hot_r_gain_and_no_gain":cal,
            "held_hot_b_gain_and_no_gain":draw(rng,[gains[2],1-gains[2]]),
            "ground_source_gain_and_no_gain":draw(rng,[gains[0],1-gains[0]]),
            "one_contact_p_interval":numbers([lo,hi]),
            "late_unfitted_stops":stops}


def pulse_threshold_trial(inventory):
    reference=json.loads((HERE/"THRESHOLDS.json").read_text())["MeV_value_and_standard_uncertainty"]
    anchor,sigma=reference["2H_Sn"]
    def response(row):
        arms=row["same_calendar_pulse"]
        return arms["split"]["mean_quanta"]-arms["joined"]["mean_quanta"]
    anchor_response=response(inventory["2"]["upper_tag_inventories"]["1"])
    assert anchor_response>0
    predictions={}
    for n,entry in inventory.items():
        energies={}
        for m,row in entry["upper_tag_inventories"].items():
            ratio=response(row)/anchor_response
            assert abs(ratio-2*(1-int(m)/int(n)))<1e-10
            energies[m]=rounded(anchor*ratio)
        predictions[n]=energies
    missed={key:{"reference_MeV":value,"standard_uncertainty_MeV":uncertainty,
                 "minimum_deficit_MeV":rounded(value-2*anchor),
                 "absolute_sum_of_reference_standard_uncertainties_MeV":rounded(2*sigma+uncertainty)}
            for key,(value,uncertainty) in reference.items() if key!="2H_Sn"}
    return {"calibration":"2H_Sn on the measured split-minus-joined pulse response of the mixed pair",
            "all_inventory_forecasts_MeV":predictions,"greatest_possible_forecast_MeV":2*anchor,
            "held_thresholds_against_any_composition":missed}


def run(*,weaken_aperture=False):
    route, first_minus, terminal=formation()
    basis, gaps=commissioned()
    standards,parent_fringe,fragment_fringe,emitted_fringe=ramsey_records(basis)
    outcomes={}
    for name,weak in (("sharp",0),("weak",.5)):
        outcomes[name],_=source_effects(basis,weak)
    # A fresh, separately compared specimen receives the same posted settings.
    # The two diagonal local unitaries leave both its original level labels fixed.
    pulse={}
    for arm,layout,mix,park in [
        ("joined","joined",False,False),("split","split",False,False),
        ("dephased_joined","joined",True,False),("dephased_split","split",True,False),
        ("turn_disabled_joined","joined",False,True),("turn_disabled_split","split",False,True)]:
        table,energy=pulse_read(basis,layout,mixture=mix,park_turn=park)
        pulse[arm]={"two_signs_and_four_levels":{k:numbers(v) for k,v in table.items()},
                    "total_gap_quanta_0_to_8":numbers(energy),
                    "mean_gap_quanta":rounded(np.dot(np.arange(9),energy))}
    source={"ordered_physical_cycle":route,"first_negative_in_schedule":list(map(str,first_minus)),
            "terminal_dimer0_other_compact_other_live":list(map(str,terminal)),
            "admission_per_original_start":str(terminal[0]),
            "emission_and_admission_by_visit_8_per_original_start":str(terminal[0]*(1-F(1,2)**8))}
    hazard={}
    direct={}
    for name,p in (("sharp",F(1,2)),("weak",F(1,4)),("fresh_delivery",F(0))):
        visiting="weak" if name=="sharp" and weaken_aperture else name
        direct[name]=direct_history(basis,visiting)
        hits, survival, gains, recapture=direct[name]
        if not np.allclose(gains,[0,float(p),float(p)],atol=1e-13,rtol=0):
            raise ValueError("one-contact receiving levels reject the specified transfer hazard")
        np.testing.assert_allclose(survival,[float((1-p)**t) for t in range(1,13)],atol=1e-13)
        for t,table in enumerate(hits):
            predicted=np.zeros((3,3))
            predicted[1,2]=predicted[2,1]=float(p*(1-p)**t/2)
            np.testing.assert_allclose(table,predicted,atol=1e-13)
        if recapture is not None:
            np.testing.assert_allclose(recapture,[0,float(p)],atol=1e-13)
        hazard[name]={"one_visit":str(p),"mean_visits":str(1/p) if p else "infinite",
                      "eventual_emission":int(bool(p)),"recapture_when_stored":0,
                      "next_visit_recapture_if_reinserted":str(p),
                      "conditional_emitted_energy_low_high":["1/2","1/2"] if p else [],
                      "first_12_emission_bins":[str(p*(1-p)**j) for j in range(12)],
                      "still_waiting_after_12":str((1-p)**12),
                      "direct_survivor_density_trace_at_1_to_12":numbers(survival),
                      "direct_source_cold_axial_upper_one_visit_gain":numbers(gains),
                      "post_capture_live_source_hot_stored_or_reinserted":numbers(recapture) if recapture else None}
    inventory=growth(basis,direct["sharp"][2])
    acquisition={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        formation_counts=draw(rng,[*first_minus,*terminal])
        cal={str(j):fringe(rng,standards[j],1.) for j in (1,2)}
        joined=fringe(rng,parent_fringe,1.)
        split=fringe(rng,fragment_fringe,1.)
        pulse_counts={name:draw(rng,rec["total_gap_quanta_0_to_8"]) for name,rec in pulse.items()}
        hot={}
        for name,record in direct.items():
            hot[name]=survival_bank(rng,record)
            back=record[-1]
            for j,arm in enumerate(("stored","reinserted")):
                hot[name][arm+"_emitter_reexcited_and_cold_after_hit"]=draw(rng,[back[j],1-back[j]]) if back else None
            if back:
                first=record[0].sum(axis=(1,2))
                # Accumulate the separately serviced hand, one actual commissioned
                # turn at every local offer. Only actual first-emission branches count.
                readings=np.cumprod(np.repeat(standards[1],len(first)))
                clock_at_emit=fringe(rng,first@readings,float(sum(first)))
                hot[name]["clock_at_first_emission_by_12"]=clock_at_emit
                p_lo,p_hi=hot[name]["one_contact_p_interval"]
                angle_lo,angle_hi=cal["1"]["phase_interval"]
                hot[name]["mean_advance_interval_from_independent_calibrations"]=numbers([angle_lo/p_hi,angle_hi/p_lo])
                phat=(p_lo+p_hi)/2
                ghat=(angle_lo+angle_hi)/2
                forecast=sum(phat*(1-phat)**(t-1)*np.exp(1j*t*ghat) for t in range(1,13))
                measured=complex(*[(v[0]-v[1])/SHOTS for v in clock_at_emit["xy_counts"]])
                # On the calibration rectangle, |dF/dp| ≤ 2/p and
                # |dF/dg| ≤ 1/p even when the sum is truncated at 12.
                bound=((p_hi-p_lo)+(angle_hi-angle_lo)/2)/p_lo+2*math.sqrt(2)*EPS
                assert abs(forecast-measured)<=bound
                clock_at_emit["forecast_xy_from_earlier_calibrations"]=numbers([forecast.real,forecast.imag])
                clock_at_emit["complex_residual_and_simultaneous_allowance"]=numbers([abs(forecast-measured),bound])
        # These arrivals are counted on every original gap-two launch, including refusals.
        original_arrival=float(terminal[0]*(1-F(1,2)**8))
        original_bank=draw(rng,[original_arrival/2,original_arrival/2,1-original_arrival])
        paired={str(j):fringe(rng,*values) for j,values in emitted_fringe.items()}
        for h,record in paired.items():
            low,high=record["phase_interval"]
            assert low<=gaps[3-int(h)]<=high
        assert paired["2"]["phase_interval"][1]<paired["1"]["phase_interval"][0]
        gain_diff=np.dot(np.arange(9),np.subtract(pulse_counts["split"],pulse_counts["joined"]))/SHOTS
        assert gain_diff-16*EPS>0
        varying={}
        for n,study in inventory.items():
            counts={}
            probabilities=[F(p) for p in study["formation"]["first_refusal_in_order"]]
            probabilities.extend([F(study["formation"][k]) for k in ("admission","other_survivors")])
            counts["original_launch_formation_bins"]=draw(rng,probabilities)
            for upper,row in study["upper_tag_inventories"].items():
                channels=dict(row["one_contact_daughter_and_emission"],still_live=row["remaining_hot_prob"])
                channel_counts=draw(rng,list(channels.values()))
                assert max(abs(c/SHOTS-prob) for c,prob in zip(channel_counts,channels.values()))<=EPS
                counts[upper]={"emission_and_survival":dict(zip(channels,channel_counts)),
                               "pulse_total_levels":{k:draw(rng,v["total_quanta_bins"])
                                                     for k,v in row["same_calendar_pulse"].items()}}
            varying[n]=counts
        acquisition[str(seed)]={"original_formation_bins":formation_counts,
            "original_arrivals_low_high_other_at_8":original_bank,
            "independent_clock_commissioning":cal,"daughter_conditioned_emitted_spectra":paired,
            "unperturbed_parent":joined,"unperturbed_fragments_same_calendar":split,
            "joint_minus_fragment_phase_interval":numbers([joined["phase_interval"][0]-split["phase_interval"][1],
                                                         joined["phase_interval"][1]-split["phase_interval"][0]]),
            "continued_emitter_and_clock":hot,"pulse_counts_0_to_8":pulse_counts,
            "additional_compact_inventory_draws":varying,
            "split_minus_joined_pulse_response_gap_units":rounded(gain_diff),
            "simultaneous_response_interval":numbers([gain_diff-16*EPS,gain_diff+16*EPS])}
    return {"source_pin":"6bf94c39e82f255cdcab6e01a8593a3ba70c69d3","formation":source,
        "clock_phase_radians_per_commissioned_contact":numbers(gaps),
        "ramsey_predictions":{"joined_phase":rounded(np.angle(parent_fringe)),
                             "separated_phase":rounded(np.angle(fragment_fringe)),
                             "daughter_selected_quadratures_and_unconditional_weight":
                                 {str(j):numbers([z.real,z.imag,v]) for j,(z,v) in emitted_fringe.items()}},
        "emitted_joint_records":{name:{"".join([s,str(h),str(j),str(k)]):rounded(v)
                                       for (s,h,j,k),v in table.items()} for name,table in outcomes.items()},
        "other_triplet_probability":0,"absorbing_readout":hazard,"reacting_pair_and_fragments":pulse,
        "formed_inventory_curve":inventory,"AME2020_connected_pulse_trial":pulse_threshold_trial(inventory),
        "sample":{"shots_per_setting":SHOTS,"seeded_draws":acquisition,
                  "simultaneous_99pct_Hoeffding_absolute_half_width":rounded(EPS),
                  "reserved_component_count_for_reported_intervals":1024,
                  "all_archived_bins_and_bounded_means_99pct_half_width_unit_range":
                      rounded(math.sqrt(math.log(2*2048/.01)/(2*SHOTS)))}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="record the calculated acquisition")
    parser.add_argument("--check",action="store_true",help="compare to the stored acquisition")
    parser.add_argument("--mutate",action="store_true",help="weaken the nominal sharp emitter contact")
    args=parser.parse_args()
    if args.write and args.mutate:
        parser.error("record mode requires the specified law")
    try:
        output=json.dumps(run(weaken_aperture=args.mutate),indent=2)+"\n"
    except ValueError as exc:
        raise SystemExit(f"FAIL: {exc}")
    filename=HERE/"results.json"
    if args.write:
        filename.write_text(output)
    elif args.check:
        if filename.read_text()!=output:
            raise SystemExit("FAIL: formed-pair daughter receipt differs")
        print("OW-17 formed-pair energy, irreversible local source cooling and pulse tables reproduce.")
    else:
        print(output,end="")
