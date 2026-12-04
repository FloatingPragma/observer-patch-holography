"""Recover a tree of first-arrival times from the five-clock shutter protocol.

The four reference stations determine five positive branch lengths. Two ranges
to H locate it on a continuation through C, giving predictions for the four
directed replies between H and B,D. This split of a published experiment is
retrospective. The intermediate vertices U,V are junctions of the fitted
timing tree. Their locations on the enrolled network are unspecified.

The actual one-appointment shutter wait adds half an appointment to every
pair. Extending each labelled tip by a quarter appointment yields the same
increase, including a tip at the internal mark C. The ordinary hand intervals
violate Euclidean negative type on A,B,C,H. The waited intervals instead
admit four Euclidean dimensions and exclude three under a symmetric common
ruler. This dimension concerns first-arrival times on the declared protocol.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import ceil, floor

import numpy as np
from sympy import Matrix

from model.experiments.contact.metric_certificate import gram_integer, leading_minors
from tools.strict_json import load
from ...row_03.local_clock_fringe.observer_readout import BUDGET, SHOTS, decode_clock
from ..instrumented_survey.replay import BOOKED_EXPOSURE


NAMES = "ABCDH"
REFERENCES = ("AB", "AC", "AD", "BC", "BD", "CD")
CALIBRATION = REFERENCES + ("AH", "CH")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact_tree(cal):
    """Use the reference quartet and two ranges to the fifth station."""
    ad_bc = cal["AD"] + cal["BC"]
    ab_cd = cal["AB"] + cal["CD"]
    ac_bd = cal["AC"] + cal["BD"]
    require(ad_bc < ab_cd == ac_bd, "Four references do not have the AD/BC split")
    # U joins A,D and V joins B,C. The three-distance formula recovers
    # each pendant length before H is considered.
    au = (cal["AD"] + cal["AB"] - cal["BD"])/2
    cv = (cal["BC"] + cal["AC"] - cal["AB"])/2
    uv = (ab_cd - ad_bc)/2
    edges = {"AU": au, "DU": cal["AD"]-au, "UV": uv, "BV": cal["BC"]-cv, "CV": cv}
    require(min(edges.values()) > 0, "Degenerate reference limb")
    # q measures how far from C the new H limb joins its path toward A.
    q = (cal["AC"] + cal["CH"] - cal["AH"])/2
    require(q == 0, "The fifth station does not continue through C")
    edges["CH"] = cal["CH"]
    return edges, {"BH": edges["BV"] + edges["CV"] + edges["CH"],
                   "DH": edges["DU"] + edges["UV"] + edges["CV"] + edges["CH"]}


def held_forecast(bounds):
    """Conditional intervals when the clock readings admit an additive tree."""
    def sum_low(p, q):
        return bounds[p][0] + bounds[q][0]

    def sum_high(p, q):
        return bounds[p][1] + bounds[q][1]

    require(sum_high("AD", "BC") < min(sum_low("AC", "BD"), sum_low("AB", "CD")),
            "Clock intervals leave the reference split unresolved")
    c_limb_low = (sum_low("BC", "AC") - bounds["AB"][1])/2
    q_high = (sum_high("AC", "CH") - bounds["AH"][0])/2
    require(0 <= q_high < c_limb_low, "Clock intervals admit a different held branch")
    # Even when q is positive, it falls along the C limb before the first
    # branch V. For either J=B,D, JH = JC + CH - 2q = JC + AH - AC.
    return {
        pair: (sum_low(via_c, "AH") - bounds["AC"][1],
               sum_high(via_c, "AH") - bounds["AC"][0])
        for pair, via_c in (("BH", "BC"), ("DH", "CD"))
    }


def gram_minors(distances):
    def d(a, b):
        return 0 if a == b else distances["".join(sorted((a, b)))]

    others = NAMES[1:]
    gram = Matrix([[(d("A", i)**2 + d("A", j)**2 - d(i, j)**2)/2
                    for j in others] for i in others])
    return [str(gram[:n, :n].det()) for n in range(1, len(others)+1)]


def waited_rank(banks, raw, factor):
    """Certify the waited Gram using the actual reuse of stationary clock records."""
    pairs = [a+b for a, b in combinations(NAMES, 2)]
    # Each sender supplies a single hand record at its given appointment.
    # Reciprocal distances under the common ruler hypothesis identify the
    # corresponding variables. Equal appointment labels on *different* owners
    # do not by themselves identify a variable.
    groups = []
    for pair in pairs:
        events = {(s[0], raw[s][1]) for s in (pair, pair[::-1])}
        touching = [g for g in groups if g & events]
        for g in touching:
            groups.remove(g)
            events.update(g)
        groups.append(events)
    indices = [next(i for i, g in enumerate(groups) if (s[0], raw[s][1]) in g) for s in pairs]
    require(len(groups) == 6, "The five-clock event identifications changed")
    # Each simultaneous bank includes its local zero. Bisect its measured
    # interval and take independent conservative bounds within each cell.
    boxes = []
    for name in NAMES:
        lo, hi = banks[name][0]
        mid = (lo + hi)/2
        boxes.append(((lo, mid), (mid, hi)))
    corners = 0
    scale = 100000
    gap = Fraction(1, 200)
    diagonal = int(2*scale**2*gap)
    for cell in product(*boxes):
        zero = dict(zip(NAMES, cell, strict=True))
        ends = []
        for events in groups:
            lo = max((banks[a][t][0] - zero[a][1])/factor for a,t in events)
            hi = min((banks[a][t][1] - zero[a][0])/factor for a,t in events)
            require(0 < lo <= hi, "Waited reply intervals differ on their common event")
            ends.append((floor(lo*scale)**2, ceil(hi*scale)**2))
        # The Gram matrix is affine in the six squared lengths. Positivity
        # at every outward-rounded corner survives their convex combinations.
        for corner in product(*ends):
            gram = gram_integer([corner[i] for i in indices])
            for i in range(4):
                gram[i][i] -= diagonal
            require(min(leading_minors(gram)) > 0, "Waited-clock rank unresolved")
            corners += 1
    return {
        "common_half_reply_groups": [[p for p, ix in zip(pairs, indices, strict=True) if ix == i]
                                     for i in range(len(groups))],
        "five_launch_zero_cells": 2**len(NAMES),
        "waited_squared_distance_corners_checked": corners,
        "waited_A_anchored_Gram_eigenvalue_lower_bound": str(gap),
    }


def finite_clock_geometry(ordinary, banks, raw, factor):
    """Certify both Euclidean conclusions for the entire simultaneous hand box."""
    weights = dict(zip(NAMES, (1, 1, -3, 0, 1), strict=True))
    # A squared Euclidean distance matrix has w'D²w = -2|sum_i w_i p_i|²
    # for zero-sum w. Choose the adverse endpoint for every signed term.
    witness = Fraction(0)
    for (a, b), bounds in ordinary.items():
        coefficient = 2 * weights[a] * weights[b]
        witness += coefficient * bounds[coefficient < 0]**2
    require(witness > 0, "The four-station Euclidean obstruction is unresolved")

    return {
        "ordinary_zero_sum_weights_ABCDH": list(weights.values()),
        "ordinary_squared_distance_witness_lower_bound": floor(witness*10000)/10000,
        **waited_rank(banks, raw, factor),
    }


def report(path, owners, manifests):
    wide = load(path)
    require(wide["archive"]["owners"] == owners and
            {f"level202-r{k}": v for k, v in wide["manifests"].items()} == manifests,
            "The five-clock survey uses a different source")
    protocol = wide["replay"]
    stations = [installation[0] for installation in wide["archive"]["installations"]]
    require(len(stations) == len(set(stations)) == len(NAMES), "Expected five distinct clock installations")
    require(protocol["clock_per_bank_tail_budget"] == BUDGET
            and protocol["held_survey"]["simultaneous_clock_tail_budget"] == len(NAMES) * BUDGET
            and protocol["clock_shots_per_quadrature"] == SHOTS
            and protocol["local_exposure_per_field_appointment"] == BOOKED_EXPOSURE,
            "Wrong clock acquisition calibration")

    def station_name(index):
        require(type(index) is int and 0 <= index < len(NAMES), "Unknown clock station index")
        return NAMES[index]

    raw = {}
    emitters = set()
    for launch in protocol["launches"]:
        a = station_name(launch["emitter_index"])
        require(a not in emitters, "Duplicate station launch")
        emitters.add(a)
        for detection in launch["remote"]:
            b = station_name(detection["station_index"])
            require(a+b not in raw and a != b, "Duplicate directed pair")
            raw[a+b] = (detection["reply"], detection["held_reply"])
    clocks = {}
    for reading in protocol["clock_reads"]:
        pair = station_name(reading["sender"]) + station_name(reading["receiver"])
        require(pair not in clocks, "Duplicate directed clock reading")
        clocks[pair] = reading
    require(len(raw) == 20 and raw.keys() == clocks.keys(), "Incomplete directed clock survey")
    # Hand intervals are given in units of locally booked exposure. Take the
    # intersection of reciprocal half replies on the common protocol scale.
    factor = 2 * Fraction(str(BOOKED_EXPOSURE))
    banks = {}
    for name, owner, bank in zip(NAMES, stations, protocol["clock_banks"], strict=True):
        require(bank["station"] == owner, "Clock bank attributed to a different station")
        hits = np.asarray(bank["hits"])
        require(hits.ndim == 3 and hits.shape[1:] == (2, 2) and hits.dtype.kind in "iu"
                and np.all((0 <= hits) & (hits <= SHOTS)), "Invalid clock quadrature counts")
        times, widths = decode_clock(hits)
        decoded = np.column_stack(((times - widths).max(axis=1), (times + widths).min(axis=1)))
        archived = np.asarray(bank["elapsed_bounds"])
        # Preserve both bounds across roundoff in the phase decoder.
        require(archived.shape == decoded.shape and np.allclose(archived, decoded, rtol=0, atol=1e-13),
                "Local clock intervals disagree with quadrature counts")
        booked = np.arange(len(archived)) * BOOKED_EXPOSURE
        require(np.all((archived[:, 0] <= booked) & (booked <= archived[:, 1])),
                "Local clock intervals exclude their booked exposure")
        banks[name] = [(Fraction(min(lo, dlo)), Fraction(max(hi, dhi)))
                       for (lo, hi), (dlo, dhi) in zip(archived, decoded, strict=True)]
    exact, delayed, measured = {}, {}, {}
    for a, b in combinations(NAMES, 2):
        key, reverse = a+b, b+a
        n, m = raw[key]
        require(raw[reverse] == (n, m) and m == n+1, "Reply symmetry or added wait changed")
        exact[key], delayed[key] = Fraction(n, 2), Fraction(m, 2)
        for field, t, tick in (("ordinary_reply_bounds", exact[key], n), ("held_reply_bounds", delayed[key], m)):
            intervals = []
            for s in (key, reverse):
                bank = banks[s[0]]
                lo, hi = bank[tick]
                archived_bank = protocol["clock_banks"][NAMES.index(s[0])]
                require(archived_bank["elapsed_bounds"][tick] == clocks[s][field], "Wrong local hand for the reply")
                intervals.append(((lo-bank[0][1])/factor, (hi-bank[0][0])/factor))
            low, high = max(i[0] for i in intervals), min(i[1] for i in intervals)
            require(low <= t <= high, "A receiving clock excludes its registered half reply")
            if field == "ordinary_reply_bounds":
                measured[key] = (low, high)

    edges, forecast = exact_tree({k: exact[k] for k in CALIBRATION})
    intervals = held_forecast({k: measured[k] for k in CALIBRATION})
    for k, value in forecast.items():
        require(value == exact[k], "Held arrival falsifies the tree prediction")
        require(max(intervals[k][0], measured[k][0]) <= min(intervals[k][1], measured[k][1]),
                "Held clocks exclude the branch prediction")
    # Two saturated triangles force A and B onto the same backward extension
    # of a minimizing geodesic C-H, giving AB <= |AC-BC| in that hypothesis.
    require(exact["AH"] == exact["AC"]+exact["CH"] and exact["BH"] == exact["BC"]+exact["CH"]
            and exact["AB"] > abs(exact["AC"]-exact["BC"]), "Exact geodesic obstruction lost")
    before, after = gram_minors(exact), gram_minors(delayed)
    require(Fraction(before[-1]) < 0 and all(Fraction(v) > 0 for v in after),
            "The one-wait Euclidean dimension control changed")

    def outward(pair):
        lo, hi = pair
        return [floor(lo*10000)/10000, ceil(hi*10000)/10000]

    return {
        "wide_readings_sha256": sha256(path.read_bytes()).hexdigest(),
        "emitter_owners": dict(zip(NAMES, stations, strict=True)),
        "exact_tree_edges_half_reply_units": {k: str(v) for k,v in edges.items()},
        "withheld_ranges": {k: {"predicted_and_observed": str(v),
                                "predicted_from_other_clock_intervals": outward(intervals[k]),
                                "reciprocal_measured_interval": outward(measured[k])}
                            for k,v in forecast.items()},
        "simultaneous_hand_coverage_lower_bound": 1 - len(NAMES)*BUDGET,
        "single_geodesic_AB_upper_bound_and_exact_reading": [str(abs(exact["AC"]-exact["BC"])), str(exact["AB"])],
        "reference_A_gram_leading_minors_ordinary_and_waited": [before, after],
        "geometry_from_finite_hand_intervals": finite_clock_geometry(measured, banks, raw, factor),
        "scope": "The material face shutters and booked hands supply an indirect arrival comparison. The withheld replies test a retrospective reconstruction. Source-dependent proper area and straight-line distances require independent spatial and clock calibrations.",
    }
