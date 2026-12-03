"""Join the two independent three-phase acquisitions on their shared A preparation."""
import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare():
    energy = json.loads((HERE/"energy.json").read_text(), parse_float=Q)
    flight = json.loads((HERE/"flight.json").read_text(), parse_float=Q)
    start = energy["radius_three_start_join"]
    if (energy["tag"] != flight["fixture"] or energy["input_sha256"] != flight["geometry_sha256"]
            or [start["start_observer"], start["precise_start_port"]] != flight["start_station_and_entry_port"]
            or start["original_facing_ports"] != [s[1] for s in flight["source_partner_mouths"]]
            or start["flight_before_start_exposures"] != flight["A_interrogation_at"]):
        raise ValueError("Energy and timing refer to different preparations")
    phases = ["half_turn","quarter_turn","zero"]  # increasing first-arrival speed
    low, middle, high = [start["arms"][phase]["after_whole_cell_yes"]["estimated_mean_exchange_energy_interval"]
                         for phase in phases]
    if not low[1] < middle[0] < middle[1] < high[0]:
        raise ValueError("Incomplete separation of the post-start energy means")
    # The fraction increases with the middle reading and decreases with
    # either endpoint. Evaluate the extreme corners on the ordered domain.
    e_lo = (middle[0]-low[1])/(high[1]-low[1])
    e_hi = (middle[1]-low[0])/(high[0]-low[0])
    v_lo, v_hi = flight["primary_whole_cell_B_speed_fraction_of_middle_between_extremes"]
    if not e_lo>v_hi:
        raise ValueError("Convexity exclusion unresolved")
    return {"tag":flight["fixture"], "cohort":"Whole-cell A=yes at exposure 4, original source and partner mouths; phase order pi, pi/2, 0.",
            "energy_fraction": [math.floor(e_lo*10**7)/10**7,math.ceil(e_hi*10**7)/10**7],
            "one_link_first_stop_speed_fraction":[float(v_lo),float(v_hi)],
            "certified_minimum_fraction_excess":math.floor((e_lo-v_hi)*10**7)/10**7,
            "scope":"E = constant + positive R times gamma(v) is increasing and convex at positive subluminal speed. Its middle fraction cannot exceed the middle speed fraction. The energy is the mean over all accepted A starts on one bank. The speed proxy is one graph link divided by mean first-detection delay among successful monitored B stops on another bank. This rejects their use as three monoenergetic free-speed readings. It does not weigh the stock in the B-selected cohort.",
            "joint_coverage":"At least 99% under the declared detector simulation, by the union of two 99.5% register bounds."}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    verify=parser.parse_args().verify
    data=json.dumps(compare(),indent=2)+"\n"
    out=HERE/"clock-comparison.json"
    if verify:
        if out.read_text()!=data:
            raise SystemExit("Joint clock comparison differs from deposit")
        print("Verified tag, post-start cohort and three-phase clock comparison.")
    else:
        out.write_text(data)
