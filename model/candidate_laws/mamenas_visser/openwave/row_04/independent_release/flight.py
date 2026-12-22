"""Release of every donor orientation, with live bookings and blind terminal readers."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import turn_reader
from .channel import (EDGES, LAB_SEEDS, SCAN_SHOTS, SOURCE_FAIL, SOURCE_SHOTS,
                      STOPS, local_operators, upper_error)

TAU = np.eye(3)/3
ARMS = ("native", "quarter_exchange", "sector_erasure")
# All terminal singles, on both labs, including lots, controls, phases and appointments.
READINGS = len(LAB_SEEDS)*len(EDGES)*len(STOPS)*len(ARMS)*13
RADIUS = math.sqrt(math.log(2*READINGS/.005)/(2*SCAN_SHOTS))
THRESHOLD = 5/6


def address(plus):
    high = [p for p, value in enumerate(plus) if value / SCAN_SHOTS - RADIUS > THRESHOLD]
    low = [p for p, value in enumerate(plus) if value / SCAN_SHOTS + RADIUS < THRESHOLD]
    return high[0] if len(high) == 1 and len(low) == 11 else None


def prepare(edge):
    initial, meter = turn_reader(law.port_vectors()[0], edge)
    sites = np.tile(TAU, (12, 1, 1)).astype(complex)
    sites[edge[0]] = initial[:3, :3]
    return sites, meter[:3, :3]


def launch_sector(edge, rng):
    """On separate original starts read every sector and flag any outside the calibrated domain."""
    ray, _ = turn_reader(law.port_vectors()[0], edge)
    materials = [ray if p == edge[0] else law.SECTORS[0]/3 for p in range(12)]
    all_inside = np.prod([law.probability(rho, law.SECTORS[0]) for rho in materials])
    miss = int(rng.binomial(SOURCE_SHOTS, max(0., min(1., 1-all_inside))))
    upper = upper_error(miss, SOURCE_SHOTS, SOURCE_FAIL/(len(EDGES)*len(LAB_SEEDS)))
    return {"all_first_sector": SOURCE_SHOTS-miss, "any_other": miss, "outside_upper": upper}


def book(rho, sigma, rng):
    mu = [law.probability(a, b) for a, b in ((rho, rho), (sigma, sigma), (rho, sigma))]
    bits = rng.random(3) < np.clip((1+np.array(mu))/2, 0, 1)
    return int(bits @ np.array([4, 2, 1]))


def is_active(code):
    aa, bb, ab = ((code >> j) & 1 for j in (2, 1, 0))
    return aa+bb-2*ab > 0


def step(sites, e, active, arm):
    a, b = e
    turn = local_operators(e, active)[0][:3, :3]
    left = turn @ sites[a] @ turn.conj().T
    right = turn @ sites[b] @ turn.conj().T
    if arm == "native":
        sites[a], sites[b] = left, right
    elif arm == "quarter_exchange":
        # Exact marginal update of an arbitrary possibly correlated joint
        # input under a classical mixture of the identity and a full swap.
        sites[a], sites[b] = .75*left + .25*right, .25*left + .75*right
    elif arm == "sector_erasure":
        sites[a], sites[b] = TAU, TAU
    else:
        raise ValueError(arm)


def scan(sites, edge, meter, rng):
    plus = np.clip([(1+law.probability(rho, rho))/2 for rho in sites], 0, 1)
    samples = rng.binomial(SCAN_SHOTS, plus).tolist()
    click = np.clip(law.probability(sites[edge[0]], meter), 0, 1)
    return {"swap_plus": samples, "fixed_frame_click": int(rng.binomial(SCAN_SHOTS, click)),
            "decoded_address": address(samples)}


def flight(edge, blind_id, rng):
    initial, meter = prepare(edge)
    states = {k: initial.copy() for k in ARMS}
    panels, tape = [], []
    for n in range(max(STOPS)+1):
        if n in STOPS:
            panels.append({"visits": n, "readers": {k: scan(s, edge, meter, rng) for k, s in states.items()}})
        if n < max(STOPS):
            slot = int(rng.integers(len(EDGES)))
            a, b = EDGES[slot]
            native = states["native"]
            code = book(native[a], native[b], rng)
            tape.append([slot, code])
            for k, sites in states.items():
                step(sites, (a, b), is_active(code), k)
    return {"blind_id": blind_id, "unsealed_source_edge": edge, "booked_orientation_and_three_signs": tape,
            "panels": panels}


def assess(flights, delta):
    summary = {}
    for index, n in enumerate(STOPS):
        levels, host_max, held, movement = [], [], [], []
        present = {k: 0 for k in ARMS}
        forecast, background = [], []
        for row in flights:
            initial = row["panels"][0]["readers"]["native"]
            src = address(initial["swap_plus"])
            if src is None or src != row["unsealed_source_edge"][0]:
                raise ArithmeticError("launch or source unblinding failed")
            bank = row["panels"][index]["readers"]
            p = bank["native"]
            if address(p["swap_plus"]) != src:
                raise ArithmeticError("native held read misses the launch address")
            for arm in ARMS:
                present[arm] += int(address(bank[arm]["swap_plus"]) == src)
            test = p["swap_plus"][src] / SCAN_SHOTS
            other = max(x / SCAN_SHOTS for j, x in enumerate(p["swap_plus"]) if j != src)
            levels.append(test - RADIUS)
            host_max.append(other + RADIUS)
            # Each of the launch and released two-copy probabilities can move by
            # 2 sqrt(eta) when the original source has a small outside component.
            allowance = 4*math.sqrt(row["source_sector"]["outside_upper"]) + 2*n*delta
            survival_bound = initial["swap_plus"][src]/SCAN_SHOTS - RADIUS - allowance
            background_bound = max(x/SCAN_SHOTS for j, x in enumerate(initial["swap_plus"]) if j != src) + RADIUS + allowance
            forecast.append(max(0., survival_bound))
            background.append(min(1., background_bound))
            if min(test+RADIUS, 1.) < survival_bound or max(0., other-RADIUS) > background_bound:
                raise ArithmeticError("the held terminal banks contradict the calibrated process forecast")
            movement.append((p["fixed_frame_click"]-initial["fixed_frame_click"])/SCAN_SHOTS)
            held.append(int(p["swap_plus"][src] == SCAN_SHOTS))
        if min(forecast) <= THRESHOLD or max(background) >= THRESHOLD:
            raise ArithmeticError("the calibrated process failed to forecast a unique local excitation")
        summary[str(n)] = {"unblinded_home_agreements": present, "lots": len(flights),
                           "native_perfect_home_banks": sum(held),
                           "weakest_held_home_plus_lower": max(0., min(levels)), "highest_held_host_plus_upper": min(1., max(host_max)),
                           "weakest_forecast_home_plus_lower": min(forecast), "highest_forecast_host_plus_upper": max(background),
                           "fixed_frame_click_shift_range": [min(movement), max(movement)]}
    return summary
