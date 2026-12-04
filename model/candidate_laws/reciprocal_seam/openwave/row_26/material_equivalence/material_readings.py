"""Reproduce the two scheduled neutral releases and the matched local hand readings."""

import argparse
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, factorial

import numpy as np

from tools.strict_json import load as load_json
from ...receipts import matches
from .material import (GUARD, HERE, KAPPA, SURVEY, calibration, finite_read,
                       phase_jet, powers, prepare, require, stock_jets, swap_term)


RECEIPT = HERE / "recoil.json"
SCALE = 10**12
TIME = Q(1,16)
DEGREE = 10
HAND_SHOTS = 2**50
HAND_LIMIT = Q(1, 8)
TAGS = (0,4)
GUARDS = (4,0)
OBSERVABLES = [*(f"one_tag_at_{j}" for j in range(6)), "outside_one_tag_sector",
               "one_tag_signed_exchange", *(f"local_tag_at_{j}" for j in range(6)),
               "all_sector_signed_exchange"]


def rounded_interval(value, error):
    return [int((value-error)*SCALE // 1), ceil((value+error)*SCALE)]


def difference(rows):
    return sum((rows[tag,0] - rows[tag,4])/2 for tag in TAGS)


def hand_probability(t):
    """Enclose (1 + sin(t))/2 on the calibrated monotone branch."""
    require(0 <= t <= HAND_LIMIT, "Hand exposure outside the calibrated branch")
    lower = sum((-1)**k*t**(2*k+1)/factorial(2*k+1) for k in range(6))
    upper = lower + t**13/factorial(13)
    return (1 + lower)/2, (1 + upper)/2


def decode_hand(hits):
    """Invert the observed frequency alone, rounding the exposure out to picounits."""
    require(0 <= hits <= HAND_SHOTS, "Invalid local hand count")
    # Four Hoeffding intervals fail jointly with probability at most 8 exp(-8).
    # One extra count covers rounding of the simulator's binomial probability.
    sample = Q(hits, HAND_SHOTS)
    tolerance = Q(1, 2**24) + Q(1, HAND_SHOTS)
    low, high = sample - tolerance, sample + tolerance
    require(high >= Q(1, 2) and low <= hand_probability(HAND_LIMIT)[1],
            "Count is inconsistent with the calibrated hand branch")
    last = int(HAND_LIMIT*SCALE)
    grid = range(last + 1)
    # Both alternating polynomial bounds increase throughout this branch.
    first_possible = bisect_left(grid, low, key=lambda n: hand_probability(Q(n, SCALE))[1])
    first_excluded = bisect_right(grid, high, key=lambda n: hand_probability(Q(n, SCALE))[0])
    return [max(0, first_possible - 1), min(last, first_excluded)]


def hand(t, rng):
    # A red/green quarter-turn opens the exchange hand at maximum sensitivity.
    for a,b in ((1,2),(2,1)):
        term = swap_term(a,b,0)
        require((term.left,term.right,term.flux,term.amplitude) == (b,a,0,1),
                "Two-colour swap disturbed charge or the facing stock record")
    low, high = hand_probability(t)
    require(high-low < Q(1,2**60), "Unresolved hand probability")
    probability = float((low+high)/2)
    hits = int(rng.binomial(HAND_SHOTS, probability))
    interval = decode_hand(hits)
    deviation = max(abs(t - Q(endpoint, SCALE)) for endpoint in interval)
    return dict(shots=HAND_SHOTS, exchanged_at_both_ends=hits,
                time_interval_picounits=interval), deviation


def report():
    calibration()
    survey = load_json(SURVEY)
    bonds = survey["source_bonds"]
    contact = bonds.index(survey["contact"])
    inward = [i for i,e in enumerate(bonds) if GUARD in e and i != contact]
    require(len(inward) == 2, "Guard does not have two inward connections")
    rng = np.random.default_rng(202612042633)
    arms, values, errors, clock_errors, jets = [], {}, {}, {}, {}
    settings = {
        "ring_and_guard": ([contact], KAPPA),
        "first_inward_only": ([contact, inward[0]], KAPPA),
        "second_inward_only": ([contact, inward[1]], KAPPA),
        "both_inward_only": ([contact, *inward], KAPPA),
        "changed_load_cost": (range(len(bonds)), 4),
    }
    one_tag_controls = {name:{} for name in settings}
    all_sector_controls = {name:{} for name in settings}
    for tag in TAGS:
        for guard in GUARDS:
            wave, links = prepare(survey, tag, guard)
            mouth = links[len(bonds)]
            center, bank = powers(wave, links, KAPPA, DEGREE)
            v, error = finite_read(bank, tag, TIME, mouth)
            values[tag,guard], errors[tag,guard] = v, error
            signed = phase_jet(bank,tag,5)
            stock = stock_jets(bank,tag,mouth,6)
            jets[tag,guard] = [*stock[:6], signed, stock[6]]
            hand_record, hand_error = hand(TIME,rng)
            speed_squared = Q(sum(x*x for x in bank[1].values()),8)
            speed = 0
            while speed**2 < speed_squared:
                speed += 1
            clock_errors[tag,guard] = speed*hand_error
            require(abs(sum(v[:7])-1) <= error, "One-tag or missed-ring probability lost")
            arms.append(dict(tag=tag, guard=guard, centered_twice_h_by=center,
                             reached_keys_at_residual=len(bank[-1]), derivative_bound=speed,
                             observer_hand=hand_record, signed_one_tag_coefficients=list(map(str,signed)),
                             all_sector_current_coefficients=list(map(str,stock[6])),
                             local_stock_coefficients=[list(map(str,row)) for row in stock[:6]],
                             nominal_expectation_picounits=[rounded_interval(x,error) for x in v]))
            for name,(indices, kappa) in settings.items():
                active = [links[i] for i in indices] + links[len(bonds):]
                _, altered = powers(wave, active, kappa, 5)
                one_tag_controls[name][tag,guard] = phase_jet(altered,tag,5)
                all_sector_controls[name][tag,guard] = stock_jets(altered,tag,mouth,5)[6]

    terms = {}
    for i, name in enumerate([*(f"local_tag_at_{j}" for j in range(6)), "one_tag_signed_exchange",
                              "all_sector_signed_exchange"]):
        terms[name] = [str(difference({arm:x[i][n] for arm,x in jets.items()}))
                       for n in range(len(jets[0,4][i]))]
    control_series = {}
    for reader, controls, full, changed in (
        ("one_tag_signed_exchange", one_tag_controls, Q(14641,640), Q(7123,1920)),
        ("all_sector_signed_exchange", all_sector_controls, Q(1837,80), Q(901,240)),
    ):
        series = {
            name: [str(difference({arm:x[n] for arm,x in row.items()})) for n in range(6)]
            for name,row in controls.items()
        }
        require(terms[reader][:6] == ["0"]*5 + [str(full)],
                f"The complete source differs in the first common {reader} coefficient")
        for name, coefficient in (("ring_and_guard", 0), ("first_inward_only", full/2),
                                  ("second_inward_only", full/2), ("both_inward_only", full),
                                  ("changed_load_cost", changed)):
            require(series[name] == ["0"]*5 + [str(coefficient)],
                    f"{reader} differs on {name}")
        control_series[reader] = series
    require(Q(terms["local_tag_at_1"][6]) * 12 == Q(terms["all_sector_signed_exchange"][5]),
            "Neighbour count differs from the incoming current at leading common order")
    avg = [difference({arm:x[i] for arm,x in values.items()}) for i in range(len(OBSERVABLES))]
    bound = sum(errors.values())/2
    timed = bound+sum(clock_errors.values())/2
    require(avg[7] > timed and avg[-1] > timed, "Hand resolution cannot certify the common transfer")
    return dict(manifests=survey["manifests"], kernel=survey["native_primary_kernel_sha256"],
                survey_sha256_lf=sha256(SURVEY.read_bytes().replace(b"\r\n",b"\n")).hexdigest(),
                owners=survey["source_owners"], ring=survey["exterior_ring"], source_bonds=bonds,
                inward_bonds=[bonds[i] for i in inward], hand_pair=survey["exterior_ring"][:2],
                exposure=str(TIME), polynomial_degree=DEGREE-1, observable_order=OBSERVABLES,
                scale=SCALE, arms=arms, mean_source_switch_coefficients=terms,
                mean_one_tag_switch_controls=control_series["one_tag_signed_exchange"],
                mean_all_sector_switch_controls=control_series["all_sector_signed_exchange"],
                mean_switch_picounits=[rounded_interval(x,bound) for x in avg],
                mean_switch_with_hand_uncertainty_picounits=[rounded_interval(x,timed) for x in avg],
                simultaneous_hand_coverage_at_least="997/1000")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2)+"\n",encoding="utf-8",newline="\n")
    else:
        require(matches(RECEIPT,result), "Material release receipt differs")
    print("Verified the coupled sources, inclusive material currents and four matched hand records.")


if __name__ == "__main__":
    main()
