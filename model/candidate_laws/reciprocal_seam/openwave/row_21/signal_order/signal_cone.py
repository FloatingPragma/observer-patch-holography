"""Distance and detection bounds for a neutral marker on the material ports."""

import argparse
from collections import deque
import json
from math import acosh, ceil, exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ...receipts import matches
from . import chart
from .clock_signal import Banks, GRID, RADIUS, RECEIVER, SENDER, SHOTS, evolve, geometry


OUT = Path(__file__).with_name("signal-cone.json")


def tail_bound(radius, time):
    """Infimum of exp(-2*mu*r + t*sinh(mu)) over mu >= 0."""
    if radius < 0 or time < 0:
        raise ValueError("A detector radius and exposure must be nonnegative")
    if 2*radius <= time:
        return 1.
    if time == 0:
        return 0.
    exponent = -2*radius*acosh(2*radius/time) + sqrt((2*radius)**2-time**2)
    return exp(exponent)


def aperture():
    rows = chart.load_chart()
    owners = sorted(rows)
    sites = {a: 12*k for k, a in enumerate(owners)}
    peers = {a: set() for a in owners}
    pairs = [(sites[a]+i, sites[a]+j) for a in owners for i, j in CELL_SEAMS]
    mouths = set()
    for a in owners:
        row = rows[a]
        for slot, b in enumerate(row["neighbors"]):
            if b <= a or b not in sites or row["ranks"][slot] is None:
                continue
            other = rows[b]
            back = row["reverse"][slot]
            if other["neighbors"][back] != a or other["ranks"][back] != row["ranks"][slot]:
                raise ValueError("The archived gateway does not return this appointment")
            p, q = sites[a]+row["ports"][slot], sites[b]+other["ports"][back]
            if p in mouths or q in mouths:
                raise ValueError("Two gateways share a physical mouth")
            mouths.update((p, q))
            pairs.append((p, q))
            peers[a].add(b)
            peers[b].add(a)
    size = 12*len(owners)
    left, right = np.array(pairs).T
    degree = np.bincount(np.r_[left, right], minlength=size)
    contrast = KAPPA*(LOADS[WEAK_UP]-LOADS[VACANT])**2
    values = np.r_[degree*(contrast+.5), np.full(2*len(pairs), -.5)]
    diagonal = np.arange(size)
    h = coo_matrix((values, (np.r_[diagonal, left, right], np.r_[diagonal, right, left])),
                   shape=(size, size)).tocsr()
    return owners, peers, h


def shell_distance(peers, source):
    distances = {source: 0}
    queue = deque([source])
    while queue:
        a = queue.popleft()
        for b in sorted(peers[a]-distances.keys()):
            distances[b] = distances[a]+1
            queue.append(b)
    return distances


def first_rare_shell(time):
    radius = 1
    while SHOTS*(tail_bound(radius, time)+.5/GRID) > .01:
        radius += 1
    return radius


def signal_panels(owners, peers, h, banks):
    panels = []
    for tag, other in ((SENDER, RECEIVER), (RECEIVER, SENDER)):
        row = chart.load_chart()[tag]
        start = 12*owners.index(tag)+row["ports"][row["neighbors"].index(other)]
        state = np.zeros(h.shape[0])
        state[start] = 1.
        distances = shell_distance(peers, tag)
        ds = np.array([distances.get(a, np.inf) for a in owners])
        cases = []
        for t in (1, 2, 4, 8):
            released = expm_multiply((-1j*t)*h, state)
            load = (abs(released.reshape(-1, 12))**2).sum(axis=1)
            if abs(load.sum()-1) > 5e-12 or load[~np.isfinite(ds)].sum() > 5e-12:
                raise ValueError("The finite port evolution lost the neutral stock")
            for r in (1, 2, 3, 5):
                p = float(load[ds >= r].sum())
                bound = tail_bound(r, t)
                if p > bound + 2e-13:
                    raise ValueError("A shell detector exceeds the distance bound")
                clicks = banks.clicks(f"shell/{tag}/{t}/{r}", p)
                if clicks/SHOTS > bound + RADIUS:
                    raise ValueError("A shell count bank exceeds its finite-shot ceiling")
                cases.append({"exposure": t, "minimum_owner_distance": r, "arrived": clicks,
                              "computed_probability_1e12": round(p*1e12),
                              "analytic_ceiling_1e12": ceil(bound*1e12)})
        panels.append({"source": tag, "source_port": int(start%12), "reachable_owners": len(distances),
                       "maximum_enrolled_distance": max(distances.values()), "shell_banks": cases})
    return panels


def local_current(banks):
    (first, _), (second, _) = geometry()
    a, b = first[0], second[0]
    rows = []
    for sign in (-1, 1):
        state = np.zeros(24, complex)
        state[[a, b]] = [sqrt(.5), sign*1j*sqrt(.5)]
        readings = []
        for t in (0., pi/6, pi/2):
            final = evolve(state, [(a, b)], t)
            readings.append(banks.clicks(f"current/{sign}/{t}", abs(final[b])**2))
        rows.append({"receiver_to_source_amplitude_imaginary_sign": sign,
                     "receiver_clicks_at_0_pi_over_6_pi_over_2": readings})
    return rows


def result():
    owners, peers, h = aperture()
    banks = Banks()
    panels = signal_panels(owners, peers, h, banks)
    current = local_current(banks)
    return {"manifest_sha256": json.loads(chart.REGISTER.read_bytes())["manifest_sha256"],
            "preparation": "one electrically neutral upper on vacant physical ports",
            "aperture_owners": len(owners), "physical_ports": h.shape[0],
            "enrolled_gateways": sum(map(len, peers.values()))//2, "issued_per_bank": SHOTS,
            "registered_marginals": len(banks.issued), "owner_weight_exponent": "-2*mu*r+t*sinh(mu)",
            "first_radius_with_at_most_one_percent_chance_of_any_click": [
                {"exposure": t, "radius": first_rare_shell(t)} for t in (.25, 1, 2, 4, 8, 16)],
            "full_aperture_releases": panels, "interface_current_banks": current}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        if not matches(OUT, record):
            raise SystemExit("Different measured neutral cone")
        print("Verified both neutral releases, their tail bounds and the current comparison.")
    else:
        print(json.dumps(record, indent=2))
