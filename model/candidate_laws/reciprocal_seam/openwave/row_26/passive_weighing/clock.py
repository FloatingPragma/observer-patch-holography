"""Read long material exposures with two gapped hands on the same enrolled side bond."""

import argparse
from fractions import Fraction as Q
import json
from math import factorial

import numpy as np

from . import counts, passive


COPIES = 2**36
SEED = 2608091
MAX_ACTION = 520
SCALE = 2**80


def hand_probabilities(action, gap_squared):
    """Return moved and positive-Y probabilities with a certified absolute error."""
    if not 0 <= action <= MAX_ACTION or gap_squared not in (1, Q(5, 4)):
        raise ValueError("Reference action or hand is outside the commissioned range")
    # Compute cos(wt) and sin(wt)/w on a 1/1024 segment, then square ten times.
    # Error tracks Euclidean distance of the complex number c+i*w*s to exp(iwt).
    x = Q(action, 1024)
    z = -gap_squared*x*x
    c = sum(z**k/factorial(2*k) for k in range(13))
    s = x*sum(z**k/factorial(2*k+1) for k in range(13))
    eps = abs(z)**13/factorial(26) + Q(9, 8)*x*abs(z)**13/factorial(27)
    def rounded(value):
        return Q(round(value*SCALE), SCALE)
    c, s = rounded(c), rounded(s)
    eps += Q(2, SCALE)
    for _ in range(10):
        c, s = rounded(c*c-gap_squared*s*s), rounded(2*c*s)
        err = eps*(2+eps) + Q(2, SCALE)
        eps = Q(-(-err*SCALE//1), SCALE)
    if eps >= Q(1, 10**15):
        raise ArithmeticError("Reference probability resolution is insufficient")
    return ((1-c)/(2*gap_squared), (1+s)/2), eps


def acquire(action, rng):
    records = []
    for w2 in (Q(1), Q(5, 4)):
        probs, _ = hand_probabilities(action, w2)
        records.append([int(rng.binomial(COPIES, min(1., max(0., float(p))))) for p in probs])
    return records


def phase_errors(booked, records):
    if len(records) != 2:
        raise ValueError("Both reference hands are required")
    bounds = []
    matches = []
    for w2, bank in zip((Q(1), Q(5, 4)), records, strict=True):
        observed = counts.binary_counts({"hand": bank}, "hand", COPIES, 2)
        target, err = hand_probabilities(booked, w2)
        delta = counts.probability_error(COPIES, err)
        deviations = [abs(Q(k, COPIES)-p) for k, p in zip(observed, target, strict=True)]
        matches.append(all(v <= delta+err for v in deviations))
        # Chord <= |delta cos|+|delta sin|; shortest angular separation
        # <= pi/2 times chord. sqrt(5)/2 < 9/8 and pi/2 < 11/7.
        freq_upper = 1 if w2 == 1 else Q(9, 8)
        chord = 2*(w2*(deviations[0]+delta+err)+freq_upper*(deviations[1]+delta+err))
        bounds.append(Q(11, 7)*chord)
    return bounds, matches


def action_error(booked, records):
    (a, b), _ = phase_errors(booked, records)
    # With d=t-booked, a,b bound |d-2*pi*m|, |sqrt(5)*d/2-2*pi*n|.
    # At t,booked in [0,520] these inequalities imply |m|<90 and |n|<100.
    # For (m,n) != (0,0), |5m^2-4n^2| >= 1, hence
    # |sqrt(5)*m/2-n| >= 1/(4*(9*90/8+100)) > 1/(4*202).
    if Q(9, 8)*a+b >= Q(6, 4*202):
        raise ValueError("The pair of reference hands does not certify the booked turn")
    return a


def run():
    source = json.loads(passive.SOURCE.read_bytes())
    hand = source["reference_hand"]
    if (hand["material_twice"] != [[17, -1], [-1, 17]]
            or hand["electric_twice"] != [[0, 0], [0, 1]]
            or hand["flux_before"] != [0, 0] or hand["flux_after"] != [3, 3]
            or hand["side_receivers"] != source["side_receivers"]):
        raise ValueError("The two recorded native hands have different gaps or locations")
    native = passive.calibration()
    calibration = passive.receipt(native)
    encoded = (json.dumps(counts.run(native), indent=2, allow_nan=False)+"\n").encode()
    if (counts.HERE/"counts.json").read_bytes() != encoded:
        raise ValueError("The energy banks or their reported uncertainty failed independent replay")
    reader = json.loads(encoded, parse_float=Q)
    if (reader["actions"] != calibration["booked_actions"] or
            reader["actions"] != list(passive.ACTIONS) or
            [reader["receiver"], reader["withheld_receiver"]] != hand["side_receivers"]):
        raise ValueError("The reference banks must cover the calibrated appointments and stations")
    weights = [Q(w) for w in reader["weights"][1:]]
    speed = Q(calibration["arrival_rate_bound_per_action"])
    rng = np.random.default_rng(SEED)
    panels = {}
    uncertainty = {}
    for site in hand["side_receivers"]:
        banks = [acquire(t, rng) for t in reader["actions"]]
        errors = [action_error(t, bank) for t, bank in zip(reader["actions"], banks, strict=True)]
        uncertainty[site] = speed*sum(abs(w)*e for w, e in zip(weights, errors, strict=True))
        panels[str(site)] = dict(moved_and_positive_y=banks,
                                 action_errors=[counts.enclosure(0, e, 10**10)[1] for e in errors])
    # A common calibration duration per setting and a separate duration at the
    # far hand can differ by at most the sum of their two measured errors.
    extra = sum(uncertainty.values())
    total = reader["any_one_held_input_halfwidth"]+extra
    if total >= counts.ENERGY_LIMIT:
        raise ArithmeticError("The clock transfer lost the promised quarter-unit resolution")
    other_owner = str(reader["withheld_receiver"])
    transferred = {}
    for name, result in reader["held"].items():
        lo, hi = result[other_owner]["energy"]
        transferred[name] = counts.enclosure(lo-extra, hi+extra)
    first = reader["actions"][0]
    slip = acquire(first + Q(6283185307179586, 10**15), rng)
    _, matches = phase_errors(first, slip)
    if matches != [True, False]:
        raise ArithmeticError("The extra turn did not isolate the second clock")
    try:
        action_error(first, slip)
    except ValueError:
        pass
    else:
        raise ArithmeticError("The reference comparison accepted an extra turn")
    bank_count = sum(len(row["arrivals"])+len(row["local"]) for phase in ("training", "validation")
                     for row in reader[phase].values())
    for row in reader["held"].values():
        bank_count += len(row["local_reference"]["counts"])
        bank_count += sum(len(row[str(site)]["arrivals"]) for site in hand["side_receivers"])
    bank_count += sum(len(bank) for panel in panels.values()
                      for appointment in panel["moved_and_positive_y"] for bank in appointment)
    bank_count += sum(map(len, slip))
    return dict(release=source["release"], run=source["run"], manifest_sha256=source["manifest_sha256"],
                copies_per_bank=COPIES, seed=SEED, allowed_action=[0, MAX_ACTION],
                total_binary_banks=bank_count, hoeffding_exponent=counts.HOEFFDING_EXPONENT,
                squared_gaps=["1", "5/4"], actions=reader["actions"], stations=panels,
                interstation_energy_allowance=counts.enclosure(0, extra)[1],
                held_halfwidth_including_transfer=counts.enclosure(0, total)[1],
                withheld_station_energy=transferred,
                extra_turn=dict(booked=first, moved_and_positive_y=slip, compatible=matches))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    payload = (json.dumps(run(), indent=2, allow_nan=False)+"\n").encode()
    output = counts.HERE/"clock.json"
    if args.verify:
        if output.read_bytes() != payload:
            raise SystemExit("Material clock comparison differs from its deposited reading")
    else:
        output.write_bytes(payload)
