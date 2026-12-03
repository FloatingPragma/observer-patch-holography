"""Survey closed tag itineraries at the v3 joint-entropy receiver on Level 1."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import dblquad

from model.candidate_laws.reciprocal_seam.openwave.row_28.waist_test.measure import clock_panel


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "runs/level1-seed2026120113.npz"
EXPECTED_HASH = "574d16d4b8dc1f89248b13d1d0348984a85098cab3195fd626b2b6affb014fd0"
CENTER = 13


def tag_instrument(graph, words):
    """Copy a fresh tag only along a snapshot read certified by received origins."""
    successors = defaultdict(list)
    contacts = 0
    for owner, row in enumerate(words):
        present = row != 65535
        versions = row >> 4
        for version in map(int, sorted(set(versions[present]) - {0})):
            origins = np.flatnonzero(present & (versions == version))
            slots = row[origins] & 3
            successors[owner, version - 1].append((owner, version))
            for slot in np.unique(slots):
                supplier = int(graph[owner, slot])
                taken = origins[slots == slot]
                if not (np.all(words[supplier, taken] >> 4 == version - 1)
                        and np.all((words[supplier, taken] & 12) == (row[taken] & 12))):
                    raise ValueError("A named supplier lacks the cited first receipt")
                successors[supplier, version - 1].append((owner, version))
                contacts += 1

    @cache
    def send(owner, version):
        launch = (owner, version)
        first = {owner: version}
        pending, seen = deque([launch]), {launch}
        while pending:
            for event in successors.get(pending.popleft(), ()):
                if event not in seen:
                    seen.add(event)
                    pending.append(event)
                    first.setdefault(event[0], event[1])
        return first

    def closed(itinerary, *, center=CENTER, launch=0):
        owner, version = center, launch
        for peer in (*itinerary, center):
            version = send(owner, version).get(peer)
            if version is None:
                return None
            owner = peer
        return version - launch

    return closed, contacts


def shape(radii, sides):
    """A positive three-dimensional Euclidean Gram matrix defines six optical ranges."""
    gram = np.diag(np.square(radii)).astype(float)
    for (i, j), side in zip(combinations(range(3), 2), sides, strict=True):
        gram[i, j] = gram[j, i] = (gram[i, i] + gram[j, j] - side**2) / 2
    if min(sides) <= 0 or np.linalg.eigvalsh(gram)[0] <= 1e-8:
        return None
    x, y, z = np.linalg.cholesky(gram)
    triangles = ((x, y), (x, z), (y, z), (y - x, z - x))
    area = sum(np.linalg.norm(np.cross(a, b)) / 2 for a, b in triangles)
    return {"optical_area": round(float(area), 10),
            "optical_volume": round(sqrt(float(np.linalg.det(gram))) / 6, 10)}


def survey(closed, n):
    replies = {i: t for i in range(n) if i != CENTER and (t := closed((i,))) is not None}
    radii = {i: t / 2 for i, t in replies.items()}
    sides, triangles = {}, Counter()
    for i, j in combinations(sorted(replies), 2):
        forward, backward = closed((i, j)), closed((j, i))
        if forward is None or backward is None:
            triangles["censored"] += 1
        elif forward != backward:
            triangles["unequal_orders"] += 1
        else:
            triangles["equal_orders"] += 1
            sides[i, j] = forward - radii[i] - radii[j]

    quartets = Counter(held_panels_with_a_return=0, complete_held_panel=0,
                       complete_held_panel_matches=0)
    witness, most_observed, maximum = None, None, 0
    for endpoints in combinations(sorted(replies), 3):
        pairs = list(combinations(endpoints, 2))
        if any(pair not in sides for pair in pairs):
            continue
        quartets["six_ranges_obtained"] += 1
        lengths = [sides[pair] for pair in pairs]
        model = shape([radii[i] for i in endpoints], lengths)
        if model is None:
            continue
        quartets["nondegenerate_optical_fit"] += 1
        checks = []
        for i, j, k in permutations(endpoints):
            predicted = radii[i] + sides[tuple(sorted((i, j)))] + sides[tuple(sorted((j, k)))] + radii[k]
            actual = closed((i, j, k))
            checks.append({"order": [i, j, k], "predicted_pulses": predicted, "read_pulses": actual})
        observed = [c for c in checks if c["read_pulses"] is not None]
        failures = sum(c["predicted_pulses"] != c["read_pulses"] for c in observed)
        quartets["held_itineraries_recorded"] += len(observed)
        quartets["held_itineraries_disagree"] += failures
        quartets["held_panels_with_a_return"] += bool(observed)
        if len(observed) == 6:
            quartets["complete_held_panel"] += 1
            if failures == 0:
                quartets["complete_held_panel_matches"] += 1
        entry = {"addresses": [CENTER, *endpoints], "radii": [radii[i] for i in endpoints],
                 "transverse_ranges_in_pair_order": lengths, **model, "held_four_leg_routes": checks}
        if witness is None:
            witness = entry
        if len(observed) > maximum:
            maximum, most_observed = len(observed), entry
    return {"completed_radial_echoes": len(replies), "two_reflector_routes": dict(triangles),
            "direct_return_pulse_counts": dict(sorted(Counter(replies.values()).items())),
            "three_reflector_routes": dict(quartets), "first_positive_tetrahedron": witness,
            "tetrahedron_with_most_held_returns": most_observed}


def mean_monomial(exponents):
    """Exact average over a uniform d-simplex in barycentric coordinates."""
    d = len(exponents) - 1
    integral = Fraction(factorial(d), factorial(d + sum(exponents)))
    for e in exponents:
        integral *= factorial(e)
    return integral


def matched_volume_control():
    """Static conformal metrics with identical light travel and vertex proper times."""
    mean_pairs = 6 * mean_monomial((1, 1, 0, 0))
    mean_product = mean_monomial((1, 1, 1, 1))
    coefficient = mean_pairs / mean_product
    assert coefficient == 252
    # Omega^3 = 1 + e h, h = sum_{i<j} b_i b_j - 252 b_0 b_1 b_2 b_3.
    # Its volume mean equals one exactly. On every boundary face the product is zero.
    mean_face_h = 3 * mean_monomial((1, 1, 0))
    area_slope = Fraction(2, 3) * mean_face_h
    assert area_slope == Fraction(1, 6)
    amplitude = 0.25

    def area_factor(e):
        def face(y, x):
            z = 1 - x - y
            return 2 * (1 + e * (x*y + y*z + z*x))**(2/3)
        value, error = dblquad(face, 0, 1, lambda x: 0, lambda x: 1 - x)
        assert error < 1e-9
        return value

    # Use these two fixed geometries for the two classes of receiver words.
    enlarged, reduced = area_factor(amplitude), area_factor(-amplitude)
    return {"volume_mean_h": str(mean_pairs - coefficient * mean_product),
            "volume_ratio_both_word_classes": 1, "vertex_clock_rate_ratio": 1,
            "null_travel_time_ratio": 1, "fractional_area_derivative_at_zero": str(area_slope),
            "amplitudes_for_agree_and_disagree_words": [amplitude, -amplitude],
            "proper_area_over_optical_area": [round(enlarged, 12), round(reduced, 12)],
            "fractional_expected_area_slope_per_unit_agreement": round(enlarged - reduced, 12),
            "face_centroid_clock_rates_relative_to_vertex":
                [round((1 + e / 3)**(1/3), 12) for e in (amplitude, -amplitude)]}


def round_ball_control(pulse_counts):
    """A radial conformal change between two adjacent sampled optical shells."""
    radii = sorted(Fraction(t, 2) for t in pulse_counts)
    assert 3 in radii and 4 in radii and not any(3 < r < 4 for r in radii)
    half = Fraction(1, 2)
    # Integrate (3+y)^2 y^4 (1-y)^4 times y^k, from 0 to 1/2.
    def moment(k):
        return sum(c * (-1)**i * comb(4, i) * half**(5+i+j+k) / (5+i+j+k)
                   for c, j in ((9, 0), (6, 1), (1, 2)) for i in range(5))
    mean = moment(1) / moment(0)
    # In 3<r<4 set y=r-3. h ∝ y^4(1-y)^4(y-mean), normalized to 1 at r=7/2.
    # h is zero elsewhere. The bound below ensures Omega^3=1+e h stays positive.
    assert moment(1) - mean*moment(0) == 0
    assert max(mean, 1 - mean) / (half - mean) < 16
    e = 1/16
    return {"common_optical_ball_radius": 3.5, "sampled_optical_radii": list(map(float, radii)),
            "centering_mean": str(mean), "integrated_volume_change_exact": "0",
            "proper_area_factors_for_agree_and_disagree": [round((1+s)**(2/3), 12) for s in (e, -e)],
            "new_boundary_clock_rates_relative_to_center": [round((1+s)**(1/3), 12) for s in (e, -e)]}


def main():
    digest = sha256(ARCHIVE.read_bytes()).hexdigest()
    if digest != EXPECTED_HASH:
        raise ValueError("Wrong archived preparation")
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        graph, words = archive["neighbors"], archive["first_receipts"]
    closed, contacts = tag_instrument(graph, words)
    last = int(max(words[CENTER][words[CENTER] != 65535] >> 4))
    # Two hand quadratures with new meter replicas, one supplied exposure pulse per commit.
    clock = clock_panel(last, 131)
    ranging = survey(closed, len(graph))
    result = {"law": "Reciprocal Seam v3", "level": 1, "observer": CENTER,
              "archive": ARCHIVE.name, "sha256": digest, "named_supplier_contacts": contacts,
              "comparison": "Fresh challenge relayed on certified snapshot reads; each designated station acknowledges on first receipt. Separate central clock hand pulsed per productive version.",
              "clock": clock, "range_survey": ranging,
              "matched_proper_volume_countermodel": matched_volume_control(),
              "round_proper_ball_control": round_ball_control(ranging["direct_return_pulse_counts"]),
              "entropy_derivatives_at_agreement_one_half_and_three_quarters": [0, -log(3)]}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
