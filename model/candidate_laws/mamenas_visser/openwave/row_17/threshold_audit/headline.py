"""Inspect fragment, spectroscopy and isotope counts. Uses only the standard library."""
import argparse
import cmath
import json
import math
from pathlib import Path


HERE=Path(__file__).resolve().parent
ALPHA=.01
FAMILY=512


def phase(row):
    coords=[]
    radii=[]
    for axis in ("X","Y"):
        pos,neg=row[axis]["outcomes"]
        total=pos+neg
        assert total==row[axis]["starts_and_route"]["number_finished"]
        coords.append((pos-neg)/total)
        radii.append(math.sqrt(2*math.log(2*FAMILY/ALPHA)/total))
    observed=complex(*coords)
    error=math.asin(min(1.,math.hypot(*radii)/abs(observed)))
    return cmath.phase(observed),error


def analyse(data,mutate=False):
    p=data["controls"]["fresh_delivered_outcomes"][2] if mutate else data["route_instrument_per_original_offer"][2]
    if abs(p-.25)>1e-10:
        raise ValueError("fresh delivery fails the observed positive transferred-register gate")
    reference=json.loads((HERE/"PHYSICAL.json").read_text())
    assert reference["helium6"]["two_neutron_separation_keV_AME2020"]>1000*reference["helium6"]["standard_uncertainty_keV"]
    for source,lab in data["stations"].items():
        for joined,departed in (("pair_joined","pair_cell_fragments"),("lower_pair_compact","lower_pair_dissociated")):
            a,e=phase(lab[joined])
            b,f=phase(lab[departed])
            diff=cmath.phase(cmath.exp(1j*(b-a)))
            assert abs(diff)<e+f
            print(source,departed,"phase difference",round(diff,6),"+/-",round(e+f,6))
        floor=lab["lower_pair_dissociated"]["two_three_four_energy_units"]["outcomes"]
        assert floor[0]>500000 and sum(floor[1:])==0
        upper=-math.expm1(math.log(ALPHA/FAMILY)/floor[0])
        imprint=lab["pair_cell_fragments"]["daughter_arrival_X_equal_different"]["outcomes"]
        deph=lab["control_banks"]["colour_read_X_equal_different"]
        assert imprint[1]==0 and abs(deph[0]/sum(deph)-.5)<.015
        beta=lab["control_banks"]["tag_exchange"]
        control=beta["tagged exterior"]
        assert sum(beta["untagged exterior"][1::2])==0
        assert abs((control[1]+control[3])/sum(control)-.5)<.015
        for case,hits in lab["beta_dictionary_wait"].items():
            first=hits["first_daughter_Z3_per_reference_tick"]
            assert sum(first)+hits["surviving_Z2"]==65536
            if case.startswith("untagged"):
                assert sum(first)==0
            else:
                period=2 if "every 2" in case else 1
                assert all(x==0 for n,x in enumerate(first,1) if n%period)
                assert .48<first[period-1]/65536<.52
        independent=lab["independent_pilot_lower_pair"]
        assert 60000<independent["joint_original_starts_ending_at_lower_edge"]<70000
        n=lab["four_core_plus_two"]["number_finished"]
        assert n>80 and lab["older_six_first_triplet"]["number_finished"]==0
        print(source,"lower-edge departures",floor[0],"wrong-energy probability <",round(upper,8),
              "six-stock departures",n,"fresh-pilot departures",independent["joint_original_starts_ending_at_lower_edge"])
    print("Finite threshold zero in the tested meter. The helium-6 beta daughter and physical half-life remain unestablished.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate",action="store_true",help="replace retained transport by the measured fresh-delivery control")
    args=parser.parse_args()
    try:
        analyse(json.loads((HERE/"results.json").read_text()),args.mutate)
    except ValueError as error:
        raise SystemExit(str(error)) from error
