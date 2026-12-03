"""Search for a clock inside a surveyed face and test the fixed-proper-volume ruler."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from .regional_ranging import tag_instrument
from ..row_27.bundle_aperture import ranges, source_mouth


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "boundary-survey-records.npz"
RESULT = HERE / "interior-ruler.json"
CENTER = 13


def survey(graph, words, stations_with_hand, start_at_reception):
    owners = range(len(graph))
    begins = {k: int(words[0, k, CENTER]) >> 4 if start_at_reception else 0 for k in owners}
    paths = [tag_instrument(graph, arm)[0] for arm in words]
    tables = [ranges(closed, owners, begins) for closed in paths]
    if any(table != tables[0] for table in tables):
        raise ValueError("A reciprocal range changed with the source word")
    # Distances are exact integer half-returns, multiplied by two for the Gram calculation.
    edge = {p: int(2 * value) for p, value in tables[0].items()}
    neighbors = {k: set() for k in owners}
    for left, right in edge:
        neighbors[left].add(right)
        neighbors[right].add(left)

    def length(i, j):
        return edge[tuple(sorted((i, j)))]

    mouths = {j: source_mouth(graph, words[0], j, CENTER) for j in owners if j != CENTER}
    counts, shell_checks = Counter(), []
    for i,j in edge:
        for k in sorted(n for n in neighbors[i] & neighbors[j] if n > j):
            a,b,c = length(i,j), length(i,k), length(j,k)
            if 2*max(a,b,c) >= a+b+c:
                continue
            counts["nondegenerate_faces"] += 1
            # Twice the 2x2 face Gram in doubled ranges; D is positive for a true triangle.
            g11, g22, g12 = 2*a*a, 2*b*b, a*a+b*b-c*c
            det = g11*g22-g12*g12
            assert det > 0
            for u in sorted(neighbors[i] & neighbors[j] & neighbors[k]):
                s,t,h = length(i,u), length(j,u), length(k,u)
                x,y = a*a+s*s-t*t, b*b+s*s-h*h
                la_num, lb_num = g22*x-g12*y, g11*y-g12*x
                height_num = 2*det*s*s - la_num*x - lb_num*y
                weights = (det-la_num-lb_num, la_num, lb_num)
                if height_num < 0:
                    kind = "inconsistent_squared_height"
                elif height_num > 0:
                    kind = "outside_face_plane"
                elif min(weights) > 0:
                    kind = "strictly_inside_face"
                elif min(weights) == 0:
                    kind = "on_face_edge"
                else:
                    kind = "coplanar_outside"
                counts["fourth_station_comparisons"] += 1
                counts[kind] += 1
                if kind == "strictly_inside_face" and u in stations_with_hand:
                    counts["interior_with_booked_terminal_hand"] += 1
                if (u == CENTER and start_at_reception and len({begins[i], begins[j], begins[k]}) == 1 and
                        len({mouths[i],mouths[j],mouths[k]}) == 3):
                    shell_checks.append({"rim": [i,j,k], "source_version_at_receivers": begins[i],
                        "lateral_half_returns": [v/2 for v in (a,b,c)],
                        "radial_half_returns": [v/2 for v in (s,t,h)],
                        "height_squared_in_versions": str(Q(height_num, 8*det)),
                        "projected_weights": [str(Q(num,det)) for num in weights]})
    return {"reciprocal_edges": len(edge), **{k: counts[k] for k in (
        "nondegenerate_faces","fourth_station_comparisons","inconsistent_squared_height","outside_face_plane",
        "coplanar_outside","on_face_edge","strictly_inside_face","interior_with_booked_terminal_hand")},
        "emitter_against_its_equal_version_three_gateway_faces": shell_checks}


def area_control():
    """Exact matched geodesic volume with identical exterior radial rods and all light timings."""
    x = sp.symbols("x")
    one = sp.Integer(1)
    inner = x**2*(1-x*x)**6
    outer_raw = (x*(1-x))**6

    def integral(poly):
        primitive = sp.Poly(poly, x).integrate()
        return primitive.eval(1) - primitive.eval(0)

    scale = integral(inner)/integral(outer_raw)
    outer = -scale*outer_raw
    assert integral(inner+outer) == 0 and scale/4**6 < 1
    # With a=1/8, place bumps on [0,a] and [2a,3a]; the first noncentral station
    # is outside 3a in this declared control. r is the common optical coordinate.
    a = sp.Rational(1,8)
    panels = {}
    for e in (-sp.Rational(1,4), sp.Integer(0), sp.Rational(1,4)):
        surplus = a**3*(integral(x**2*((1+e*inner)**3-1)) +
                         integral((x+2)**2*((1+e*outer)**3-1)))
        # For a fixed geodesic ball volume 4*pi/3, its boundary lies outside both bumps.
        radius_cubed = one-3*surplus
        assert radius_cubed > (3*a)**3
        # At small coordinate r, Omega=1+e*r²/a²+O(r⁴).
        # dV/(4pi)=r² Omega³ dr. Holding V=4pi l³/3 gives
        # r=l-3e*l³/(5a²)+O(l⁵); area=4pi r² Omega(r)².
        coefficient = 4*e/(5*a*a)
        panels[str(e)] = {
            "proper_radial_length_difference_at_all_exterior_stations": str(a*e*integral(inner+outer)),
            "clock_rate_ratio_at_center_and_all_exterior_stations": "1",
            "prospective_static_clock_rate_at_r_a_over_sqrt7_relative_to_center":
                float(1+e*sp.Rational(1,7)*sp.Rational(6,7)**6),
            "null_path_and_coordinate_flight_time_ratio": "1",
            "proper_volume_over_flat_at_fixed_optical_radius_half":
                str(1+3*surplus/sp.Rational(1,2)**3),
            "proper_volume_over_target": str(radius_cubed+3*surplus),
            "outer_radius_cubed_at_target": str(radius_cubed),
            "proper_area_over_flat_area_at_target": float(radius_cubed**sp.Rational(2,3)),
            "equal_volume_small_ball_area_ratio_quadratic_coefficient": str(coefficient)}
    upper = panels["1/4"]["proper_area_over_flat_area_at_target"]
    lower = panels["-1/4"]["proper_area_over_flat_area_at_target"]
    assert lower < 1 < upper
    return {"central_profile": "Omega=1+e*x^2*(1-x^2)^6 for x=r/a in [0,1]",
            "compensating_profile": "Omega=1-e*C*(x*(1-x))^6 for x=(r-2a)/a in [0,1]",
            "C": str(scale), "a_in_flat_target_radius_units": str(a), "panels": panels,
            "geometric_control": "All stationary stations are either central or outside the support. "
                "Within any finite stationary flat survey the support may be rescaled below the nearest positive station radius.",
            "source_portfolio_area_contrast_over_flat_area_if_matching_words_take_positive_profile":
                (upper-lower)/4,
            "fixed_volume_uniform_flat_assignment_contrast": 0}


def run():
    with np.load(SOURCE, allow_pickle=False) as raw:
        words, graph, rows = (raw[key] for key in ("receipts","graph","rows"))
        if words.shape != (4,80,80) or np.any(words == 65535) or not np.all((words & 0xfff3) == (words[0] & 0xfff3)):
            raise ValueError("Different four-arm source journey")
        hands = set(np.flatnonzero(np.all(rows[:,:,22] == 1,axis=0)).tolist())
        return {"observer": CENTER, "source_record_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
                "matched_native_terminal_hands": sorted(hands),
                "at_first_source_reception": survey(graph, words, hands, True),
                "at_own_version_zero": survey(graph, words, hands, False),
                "matched_proper_ball_ruler_control": area_control()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if json.loads(RESULT.read_text()) != result:
            raise ValueError("Interior-ruler receipt differs")
        print("Verified all reciprocal surveys and matched-proper-ball controls.")
    else:
        RESULT.write_text(json.dumps(result, indent=2)+"\n")
