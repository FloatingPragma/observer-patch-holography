"""Measure the born upper and its parent in identically commissioned bond calorimeters."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from model.executable_model.carrier import CELL_SEAMS

HERE = Path(__file__).resolve().parent
CAMERA = HERE.parents[5] / "large-defect-collider/docs/LSS/data/player-electric/row9.json"
OUT = HERE / "daughter-chamber.json"
EMPTY, UPPER, LOWER, DOUBLE = 0, 4, 5, 6
LOAD = (0, 1, 1, 1, 1, 1, 2)
SHOTS = 1 << 18
HALF = Fraction(1, 2)


def local_links(port):
    return sorted(b if a == port else a for a, b in CELL_SEAMS if port in (a, b))


def certified_route():
    archive = json.loads(CAMERA.read_bytes())
    receipt = json.loads((HERE / "shard-receiver.json").read_bytes())
    assert sha256(CAMERA.read_bytes()).hexdigest() == receipt["camera_sha256"]
    rows = {row[0]: row for row in archive["nodes"]}
    matched = receipt["read"]["matched"]
    donor, partner, neutral, receiver, probe = matched["offsets"]
    assert neutral == donor

    def port_pair(a, b, rank):
        aa, bb = rows[a], rows[b]
        i, j = aa[4].index(b), bb[4].index(a)
        assert aa[5][i] == j and bb[5][j] == i and aa[7][i] == bb[7][j] == rank
        return [aa[3][i], bb[3][j]]

    birth_ports = port_pair(donor, partner, matched["birthRank"])
    handoff_ports = port_pair(neutral, receiver, matched["receiverRank"])
    assert rows[donor][8][5:7] == [-3, 0]
    assert rows[partner][8][5:7] == [0, -3]
    assert rows[receiver][8][5:7] == [0, 0]
    assert sum(abs(t.amplitude) ** 2 for t in repair_terms(DOUBLE, EMPTY)
               if t.left == UPPER and t.right == LOWER) > 0
    quiet = repair_terms(UPPER, EMPTY)
    booked = swap_term(UPPER, EMPTY)
    assert len(quiet) == 1 and quiet[0].right == EMPTY
    assert booked.right == UPPER and booked.flux == 0
    return dict(camera_sha256=receipt["camera_sha256"], offsets=matched["offsets"],
                birth_ports=birth_ports, birth_rank=matched["birthRank"],
                booked_test_ports=handoff_ports, later_primary_rank=matched["receiverRank"],
                receiver_internal_ports=local_links(handoff_ports[1]),
                parent_internal_ports=local_links(birth_ports[0]),
                archived_onward_booking=rows[neutral][8][7] >= 0)


@cache
def pointers(center, neighbour):
    term = swap_term(center, neighbour)
    assert swap_term(term.left, term.right, term.flux).flux == 0
    overlap = int((center, neighbour, 0) == (term.left, term.right, term.flux))
    return (LOAD[center] - LOAD[neighbour]) ** 2, HALF * (1 - overlap)


def score(center, bath):
    return sum(8 * squared + odd for squared, odd in (pointers(center, x) for x in bath))


def readings(bath):
    ref = score(EMPTY, bath)
    return {name: score(stock, bath) - ref for name, stock in
            (("upper", UPPER), ("lower", LOWER), ("double", DOUBLE))}


def independent_stations(route):
    """Give each physical station its own empty-input bank and local port chart."""
    rng = np.random.default_rng(930203)
    bath_settings = ((EMPTY, EMPTY, EMPTY, UPPER, UPPER),
                     (EMPTY, EMPTY, EMPTY, LOWER, LOWER), (EMPTY,) * 5)
    shots = 1 << 20
    radius = sqrt(log(2 * 3 * 7 * 5 / .01) / (2 * shots))
    owners = route["offsets"]
    stations = ((owners[0], route["birth_ports"][0], (EMPTY, DOUBLE)),
                (owners[1], route["birth_ports"][1], (EMPTY, LOWER)),
                (owners[3], route["booked_test_ports"][1], (EMPTY, UPPER, LOWER)))
    tests = []
    for bath in bath_settings:
        measurements, banks = [], []
        for owner, port, controls in stations:
            counts, means = {}, {}
            for center in controls:
                probes = []
                for neighbour in bath:
                    squared, odd = pointers(center, neighbour)
                    probes.append([squared, int(rng.binomial(shots, float(odd)))])
                counts[str(center)] = probes
                means[center] = sum(8 * square + clicks / shots for square, clicks in probes)
            measurements.append({x: means[x] - means[EMPTY] for x in controls})
            banks.append(dict(owner=owner, port=port, neighbours=local_links(port), banks=counts))
        source = measurements[0][DOUBLE] - measurements[1][LOWER]
        upper, charged_control = measurements[2][UPPER], measurements[2][LOWER]
        lo = (upper - 10 * radius) / (source + 20 * radius)
        hi = (upper + 10 * radius) / (source - 20 * radius)
        exact = readings(bath)
        assert lo <= exact["upper"] / (exact["double"] - exact["lower"]) <= hi
        if bath.count(UPPER) == 2:
            assert 0 < lo < hi < .1 and charged_control - 10 * radius > (source + 20 * radius) / 10
        tests.append(dict(bath=list(bath), three_station_banks=banks, source=source,
                          neutral=upper, charged_control=charged_control, interval=[lo,hi]))
    return dict(shots_per_setting=shots, source_99pct_radius=20*radius,
                receiver_99pct_radius=10*radius, tests=tests)


def run():
    route = certified_route()
    assert len(route["receiver_internal_ports"]) == len(route["parent_internal_ports"]) == 5
    rng = np.random.default_rng(930202)
    # 6 baths x 4 center settings x 5 bonds, each with an independently seeded
    # sharp exchange bank. Squared load is deterministic on these sharp preparations.
    radius = sqrt(log(2 * 120 / .01) / (2 * SHOTS))
    arms = []
    for blanks in range(6):
        bath = [EMPTY] * blanks + [UPPER] * (5 - blanks)
        exact = readings(bath)
        banks = {}
        for name, stock in (("vacancy", EMPTY), ("upper", UPPER), ("lower", LOWER), ("double", DOUBLE)):
            samples = []
            for x in bath:
                squared, odd = pointers(stock, x)
                samples.append([squared, int(rng.binomial(SHOTS, float(odd)))])
            banks[name] = samples
        def estimated(stock):
            return sum(8 * squared + odd / SHOTS for squared, odd in banks[stock])
        deltas = {key: estimated(key) - estimated("vacancy") for key in exact}
        source_drop = exact["double"] - exact["lower"]
        measured_source = estimated("double") - estimated("lower")
        assert all(abs(float(exact[key]) - measured) <= 10 * radius for key, measured in deltas.items())
        assert abs(float(source_drop) - measured_source) <= 10 * radius
        tenth = source_drop / 10
        if blanks == 3:
            assert 0 < deltas["upper"] - 10 * radius
            assert deltas["upper"] + 10 * radius < (measured_source - 10 * radius) / 10
            assert deltas["lower"] - 10 * radius > (measured_source + 10 * radius) / 10
        arms.append(dict(vacancies=blanks, upper_neighbours=5-blanks,
                         exact={k: str(v) for k, v in exact.items()},
                         measured=deltas, raw_bond_controls=banks,
                         source_drop_after_lower_remains=str(source_drop), measured_source_drop=measured_source,
                         upper_fraction_of_source_drop=str(exact["upper"]/source_drop) if source_drop>0 else None,
                         upper_fraction_99pct_interval=[(deltas["upper"]-10*radius)/(measured_source+10*radius),
                                                       (deltas["upper"]+10*radius)/(measured_source-10*radius)]
                             if deltas["upper"]>10*radius and measured_source>10*radius else None,
                         upper_fraction_of_positive_parent=str(exact["upper"]/exact["double"]) if exact["double"]>0 else None,
                         positive_below_tenth_source_drop=bool(0 < exact["upper"] < tenth),
                         birth_internal_meter_drop=str(exact["double"]-exact["upper"]-exact["lower"])))
    # Enumerate the settings whether or not either reading first looks favourable.
    accepted = Counter()
    for bath in product(range(7), repeat=5):
        obs = readings(bath)
        source_drop = obs["double"] - obs["lower"]
        is_light = 0 < 10 * obs["upper"] < source_drop
        assert is_light == (bath.count(EMPTY) == 3 and bath.count(UPPER) == 2)
        if is_light:
            accepted["upper"] += 1
            if 0 < 10 * obs["lower"] < source_drop:
                accepted["also_lower"] += 1
        assert obs["lower"] - obs["upper"] == HALF * (bath.count(UPPER) - bath.count(LOWER))
    assert arms[3]["upper_fraction_of_positive_parent"] == "17/195"
    assert arms[3]["upper_fraction_of_source_drop"] == "17/176"
    assert arms[5]["upper_fraction_of_positive_parent"] == "17/65"
    assert arms[5]["upper_fraction_of_source_drop"] == "17/48"
    # Swap upper and lower throughout the bath, preserving every load and drive.
    flip = readings((EMPTY, EMPTY, EMPTY, LOWER, LOWER))
    assert flip["upper"] == Fraction(19,2) and flip["lower"] == Fraction(17,2)
    # The existing independent work weight has the same registered inputs
    # in every commissioned-bath arm; only the added diagnostic contacts differ.
    native = json.loads((HERE / "shard-receiver.json").read_bytes())["read"]["workHalfUnits"]
    assert native["formation"] == {"site": 2, "bond": 2}
    assert native["transfer"] == native["empty"] == {"site": 0, "bond": 0}
    assert arms[3]["birth_internal_meter_drop"] != arms[5]["birth_internal_meter_drop"]
    # Mix a fraction f of 3-vacancy preparations with 4-vacancy ones.  Meters
    # are linear on that mixture. The threshold crossing solves U(f)=P(f)/10.
    clean, dirty = readings((EMPTY,)*3 + (UPPER,)*2), readings((EMPTY,)*4 + (UPPER,))
    def margin(obs):
        return (obs["double"] - obs["lower"]) / 10 - obs["upper"]
    f = margin(clean) / (margin(clean) - margin(dirty))
    assert f == Fraction(3,154)
    return dict(route=route, upper_charge_thirds=CHARGE_THIRDS[UPPER],
                independent_three_station_calibration=independent_stations(route),
                squared_load_coefficient=8, shots_per_bond_and_setting=SHOTS,
                simultaneous_99pct_radius_above_matched_vacancy=10 * radius,
                six_upper_bath_settings=arms, all_sharp_bath_words=7**5,
                positive_upper_below_tenth_count=accepted["upper"],
                also_positive_lower_below_tenth_count=accepted["also_lower"],
                source_threshold_four_vacancy_admixture=str(f),
                three_vacancies_two_lower_control={k:str(v) for k,v in flip.items()},
                independent_native_site_bond_weights_half_gap_units=native)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    result = run()
    if args.verify:
        assert result == json.loads(OUT.read_bytes())
    else:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    print("Native branch delivered zero electric charge. Checked all", result["all_sharp_bath_words"],
          "sharp chamber backgrounds.", result["positive_upper_below_tenth_count"],
          "give a positive neutral mean below one tenth of the source drop.")
