"""Test two transfer itineraries compatible with the same version at 397."""

from math import dist, sqrt, pi, hypot
import json
from . import settle as s, travel


def load(stem):
    return json.loads((s.HERE / (stem + ".json")).read_bytes())


def report():
    histories = load("past")
    long, short = histories["meter"], histories["short"]
    if (
        long["root55"] != short["root55"]
        or long["private55"] != short["private55"]
        or long["incoming55"] != short["incoming55"]
    ):
        raise ValueError("different prior information")
    model = load("large-results")
    if long["first_return"] != model["comparisons"]["original"]["first_return"]:
        raise ValueError("different itinerary")
    # Delivery verification checks this chart exactly for each sphere.
    faces = s.sphere.sphere(3)
    xyz = travel.geometry.chart(faces).xyz
    visits = [397] + [j for _, _, j in short["first_return"]]
    (shared,) = set.intersection(*(set(faces[i].tolist()) for i in visits))
    # For each exchange pick a point on its shared edge, slightly away
    # from the common corner. A physical hypothesis on these events only.
    points = []
    for i, j in zip(visits, visits[1:]):
        (v,) = (set(faces[i]) & set(faces[j])) - {shared}
        raw = 0.999 * xyz[shared] + 0.001 * xyz[v]
        points.append(raw / hypot(*raw))
    # At both A closes the detector may use the common corner.
    points = [xyz[shared]] + points + [xyz[shared]]
    # Exhibit a possible pause at 441 between the second and third transfers.
    points.insert(3, xyz[shared])
    pmin = model["scale"]["product_range"][0]
    wmax = sqrt(3 * sqrt(3) * len(faces) / (16 * pi) * 2 / (9 * pmin)) + 1e-8
    legs = [wmax * dist(i, j) for i, j in zip(points, points[1:])]
    return dict(
        shared_vertex=shared,
        short=visits,
        short_faces=faces[visits].tolist(),
        max_W=wmax,
        short_leg_lengths=legs,
        short_lengths_per_interval=[sum(legs[:3]), sum(legs[3:])],
        long_minimum=model["lower"],
        available=model["writes"],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
