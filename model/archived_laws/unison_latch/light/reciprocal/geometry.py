"""Conditional range bounds for the first reciprocal exchange on L1 202612922."""

import json
from math import acos, hypot, sqrt

import numpy as np

from ....unison_reply import front
from ..refinement import chart, read
from ..windows import held, response, schedule

SEED, HOMES = 202612922, (24, 62)
EPS = 1e-5
RHO, STEP = response.RHO, response.STEP
SMALL, TAIL = 1e-13, 1e-8  # a/T and fraction of period for all appointments


def opening():
    (trial,) = [data for key, data in held.load() if key == (SEED, 0, -1, 0)]
    info, tape, _ = trial
    np.testing.assert_array_equal(
        tape["lab"][0, list(HOMES)], [[62, 2, 27], [24, 63, 21]]
    )
    np.testing.assert_array_equal(
        read.words(info)[0, list(HOMES)], [[22, 40, 40], [58, 40, 40]]
    )
    return info, tape["lab"][0]


def peak_floor(distance, budget, eps=EPS):
    """Necessary sup T/a from the weighted travel inequality."""
    if not 0 < distance <= budget or not 0 < eps < 1:
        raise ValueError("positive causal budget covering the separation required")
    return distance**2 / (budget + sqrt(budget**2 - distance**2)) / eps


def static_limit(before, after, eps=EPS):
    """Largest a/T allowing proper time 1-eps before the kick and causal return."""
    if min(before, after) <= 0 or not 0 < eps < 1:
        raise ValueError("positive separation and finite loss allowance required")
    slack = eps * (2 - eps)
    return slack / (after + hypot((1 - eps) * after, sqrt(slack) * before))


def bounds(distance, half, rest):
    """First price just the endpoints. Then impose the first-kick location."""
    scale = sqrt(EPS * (2 - EPS)) / distance
    return dict(
        distance=distance,
        min_loss_at_b1=1 - sqrt(1 - (distance / 6) ** 2),
        necessary_peak_lapse_at_b1=hypot(1 - EPS, distance / 6),
        max_static_a_over_T=scale,
        max_static_b=6 * scale,
        max_static_loop_speed_at_step=STEP * scale,
        min_rms_T_over_a=1 / scale,
        min_peak_T_over_a_if_Q6=peak_floor(distance, 6),
        first_site_to_home=half,
        post_kick_min_peak_T_over_a=half / EPS,
        first_site_max_a_over_T=static_limit(half, half),
        first_site_max_loop_speed_at_step=STEP * static_limit(half, half),
        via_remaining_sites_min=rest,
        via_remaining_sites_max_a_over_T=static_limit(half, rest),
    )


def serial_check(slot, visits, lengths):
    """A hypothetical compressed schedule for the first write."""
    order = [int(slot[x, y]) for x, y in front._contacts(visits)]
    size = len(order)
    if sorted(order) != list(range(len(lengths) - len(slot))):
        raise ValueError("incomplete order")
    rank = np.argsort(order)
    stops = slot[np.arange(len(slot))[:, None], visits]
    if np.any(stops < 0) or np.any(np.diff(rank[stops], axis=1) <= 0):
        raise ValueError("invalid local order")
    home = np.arange(len(slot))[:, None] + size
    route = np.hstack((home, stops, home))
    legs = lengths[route[:, :-1], route[:, 1:]]
    speed = SMALL * (size + 1) * float(legs.max()) / TAIL
    if speed >= 1 or TAIL > EPS:
        raise ValueError("infeasible timing example")
    return dict(
        slots=size + 1,
        max_arc=float(legs.max()),
        max_leg_speed=speed,
        pre_kick_proper_time_lower=1 - TAIL,
        a_over_T=SMALL,
        loop_speed=SMALL * STEP,
    )


def report():
    info, visits = opening()
    edges, n = chart.bearings(info)
    faces = np.asarray(info["faces"])
    home = chart.unit(n[faces].sum(axis=1))
    points = np.vstack((chart.unit(n[edges].sum(axis=1)), home))
    curved, slot = schedule.sites(info)
    chord = RHO * np.linalg.norm(points[:, None] - points[None, :], axis=-1)
    surface = 2 * RHO * np.arcsin(np.minimum(1, chord / (2 * RHO)))
    x, y = HOMES
    m = len(edges)
    site = slot[x, y]

    def price(metric):
        half = float(metric[site, m + x])
        np.testing.assert_allclose(half, metric[site, m + y], atol=1e-14, rtol=0)
        legs = []
        for dst in HOMES:
            route = np.r_[slot[dst, visits[dst]], m + dst]
            if route[0] != site:
                raise ValueError("first site changed")
            legs.append(float(metric[route[:-1], route[1:]].sum()))
        return bounds(float(metric[m + x, m + y]), half, min(legs))

    direct, mask = response.shell(info)
    angle = np.arccos(np.clip(n @ n.T, -1, 1))
    np.fill_diagonal(angle, 0)
    for distances in (direct, RHO * angle[edges].min(axis=1)):
        np.testing.assert_array_equal(np.ceil(SMALL * distances / (SMALL * STEP)), mask)
    interior = price(curved)
    return dict(
        seed=SEED,
        homes=list(HOMES),
        site=int(site),
        theta=acos(float(home[x] @ home[y])),
        eps=EPS,
        curved=interior,
        flat_chord=price(chord),
        surface=price(surface),
        curved_mean_G_times_T_squared_min=3 * interior["min_rms_T_over_a"] ** 2,
        curved_peak_if_Q_at_most=peak_floor(
            interior["distance"], 6 / (1 - response.EPS)
        ),
        curved_mean_G_first_site_min=3
        * (interior["first_site_to_home"] * (1 + 1 / sqrt(2))) ** 2
        / EPS,
        checked_bins_per_mask=int(mask.size),
        serial_example=serial_check(slot, visits, surface),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
