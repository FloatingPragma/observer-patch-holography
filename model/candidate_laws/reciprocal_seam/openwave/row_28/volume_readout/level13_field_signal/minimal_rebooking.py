"""Certify fewest added gateway bookings for the bounded Level 13 low-band control."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations
import json

from .aperture import HERE, REPORT, band, incidence, require, sides, edge


OUT = HERE / "minimal-rebooking.json"


def is_positive_definite(matrix):
    """Sylvester with leading principal minors from fraction-free Bareiss."""
    a = [row.copy() for row in matrix]
    n, previous = len(a), 1
    for k in range(n):
        p = a[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(i, n):
                quotient, remainder = divmod(a[i][j] * p - a[i][k] * a[k][j], previous)
                require(not remainder, "Non-exact fraction-free pivot")
                a[i][j] = a[j][i] = quotient
        previous = p
    return True


def search():
    raw = REPORT.read_bytes()
    data = json.loads(raw)
    bounds = data["rebooked_control"]
    all_faces = list(map(tuple, bounds["faces"]))
    declared_bookings = list(map(tuple, bounds["require_new_bookings"]))
    rim, gram = incidence(all_faces)
    missing = {z for z, enrolled in zip(rim, bounds["enrolled_in_archive_by_edge"], strict=True)
               if not enrolled}
    require(missing == set(declared_bookings) and len(declared_bookings) == 15
            and len(all_faces) == 31 and len(all_faces[0]) == 5,
            "Different bounded geometry or current bookings")
    booking_mask = {e: 1 << i for i, e in enumerate(declared_bookings)}
    face_masks = [sum(booking_mask.get(edge(a, b), 0) for a, b in sides(f)) for f in all_faces]
    neighbours = [tuple(j for j, x in enumerate(row) if x < 0) for row in gram]

    def component(mask):
        seen = {0}
        q = [0]
        for i in q:
            for j in neighbours[i]:
                if j not in seen and (mask & face_masks[j] == face_masks[j]):
                    seen.add(j)
                    q.append(j)
        return tuple(sorted(seen))

    face_distance = {0: 0}
    todo = [0]
    for i in todo:
        for j in neighbours[i]:
            if j not in face_distance:
                face_distance[j] = face_distance[i] + 1
                todo.append(j)
    require(len(face_distance) == 31 and max(face_distance.values()) == 3, "Different face ball")

    @cache
    def excludes_low(face_ids):
        test = [[gram[i][j] - (i == j) for j in face_ids] for i in face_ids]
        return is_positive_definite(test)

    radius_two = tuple(i for i in range(len(all_faces)) if face_distance[i] <= 2)
    require(excludes_low(radius_two), "Even a fully rebooked radius 2 should not qualify")
    counts = {}
    answers = []
    for n in range(8):
        checked = 0
        found = []
        for indexes in combinations(range(len(declared_bookings)), n):
            selection = sum(1 << i for i in indexes)
            chart = component(selection)
            checked += 1
            if not excludes_low(chart):
                found.append((indexes, chart))
        counts[n] = {"subsets": checked, "not_excluded": len(found)}
        if found:
            answers = found
            break
    require(len(answers) == 1 and len(answers[0][0]) == 7, "Different qualifying subset")
    booking_ix, chart_ix = answers[0]
    booked = [declared_bookings[i] for i in booking_ix]
    qualified_faces = [all_faces[i] for i in chart_ix]
    cert = band(qualified_faces)
    require(cert["certifies_positive_lambda_below_one"], "Need a strict positive control")
    return {"archive_aperture_sha256": sha256(raw).hexdigest(),
            "scope": "Minimum added bookings within the fixed radius-three geometric face ball "
                     "around the named enrolled pentagon. Not a global minimum.",
            "fully_rebooked_radius_2": {"faces": len(radius_two), "excludes_lambda_through_one": True},
            "number_added_bookings": len(booked), "booked_edges": booked,
            "faces": qualified_faces, "face_indices_in_radius_3_control": chart_ix,
            "subsets_by_size": counts, "distinct_chart_tests": excludes_low.cache_info().misses,
            "band": cert}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    result = json.dumps(search(), indent=2, sort_keys=True) + "\n"
    if a.verify:
        require(OUT.read_text() == result, "Bounded minimality result differs")
        print("Verified exact bounded search: 7 bookings are necessary and sufficient here")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
