"""Realize the owner exchange through distinct physical mouths and test its timing cost."""

import argparse
import json
from math import pi
from pathlib import Path

import networkx as nx
import numpy as np

from model.experiments.joined_seam.replay import KAPPA, VACANT, WEAK_UP
from ...electric import swap_term
from ..receipts import matches
from ..row_12.submission_preparation import headline
from .matter_band import band_frequency
from .port_transfer import port_board


OUT = Path(__file__).with_name("routed-matter.json")


def expose(state, a, b, exposure):
    """Apply one physical bond on the single-neutral register, including the contrast phase."""
    hold = np.exp(-1j * (KAPPA + 0.5) * exposure)
    c, s = hold * np.cos(exposure / 2), 1j * hold * np.sin(exposure / 2)
    left, right = state[a].copy(), state[b].copy()
    state[a], state[b] = c * left + s * right, s * left + c * right


def archive_routes():
    data = headline.HERE / "data"
    setup = headline.read_receipt(data, "calibration-and-chart.json")
    receipt = headline.read_receipt(data, "electric-endpoint.json")
    physical, _, _ = headline.chart(receipt, setup)
    chart = setup["chart"]
    admitted = set(port_board().gateways)
    local = nx.Graph()
    local.add_edges_from(sorted(tuple(sorted(e)) for e in chart["internal_edges"]))
    cells = chart["cells"]
    # Keep one data port at 0 in every owner, irrespective of its gateway assignment.
    # Each column includes ten source amplitudes plus one isolated phase-reference port.
    slots = [12 * i for i in range(len(cells))] + [12 * len(cells)]
    initial = np.eye(slots[-1] + 1, dtype=complex)[:, slots]
    routes = []
    for i, a, j, b in chart["gateways"]:
        steps = []
        for owner, mouth in ((i, a), (j, b)):
            path = nx.shortest_path(local, 0, mouth)
            steps.extend((12*owner + p, 12*owner + q) for p, q in zip(path, path[1:]))
        gateway = (12*i + a, 12*j + b)
        if any(tuple(sorted(pair)) not in physical for pair in [*steps, gateway]):
            raise ValueError("A routed partial exchange leaves the physical port chart")
        # A pi-pulse implements the complete neutral exchange, and reversing the word
        # returns every spectator. Test all input columns before composing different gates.
        logical = np.eye(len(slots), dtype=complex)
        physical_map = initial.copy()
        angle = pi / 6
        for p, q in steps:
            expose(physical_map, p, q, pi)
        expose(physical_map, *gateway, angle)
        for p, q in reversed(steps):
            expose(physical_map, p, q, pi)
        expose(logical, i, j, angle)
        if np.max(abs(physical_map - initial @ logical)) > 2e-13:
            raise ValueError("A spectator, relative phase or logical amplitude differs")
        routes.append({"owners": [cells[i]["offset"], cells[j]["offset"]], "mouths": [a, b],
                       "archived_enrollment": (i, a, j, b) in admitted,
                       "internal_forward_edges": [list(pair) for pair in steps]})
    for f in (-3, 0, 5):
        for pair in ((VACANT, WEAK_UP), (WEAK_UP, VACANT), (VACANT, VACANT)):
            term = swap_term(*pair, f)
            if (term.left, term.right, term.flux, term.amplitude, term.collar) != (*reversed(pair), f, 1, None):
                raise ValueError("Routing leaves a distinguishable field or collar history")
    return {"chart_sha256": headline.DIGESTS["calibration-and-chart.json"], "data_port": 0,
            "tested_columns_including_parked_reference": len(slots), "gateways": routes,
            "native_seams": len(physical)}


def routed_period(u, v, delta):
    """One symmetric cycle of three disjoint bond matchings, in the two-component phase basis."""
    identity = np.eye(2)
    def exchange(phase, t):
        off = np.exp(-1j * phase)
        permutation = np.array([[0, off], [off.conjugate(), 0]])
        # All three matchings cover every owner. Their common scalar is retained by
        # the physical gates and cancels in this carrier-referenced comparison.
        return np.cos(t / 2) * identity + 1j * np.sin(t / 2) * permutation
    a = exchange(0, delta / 2)
    b = exchange(u, delta / 2)
    return a @ b @ exchange(v, delta) @ b @ a


def operator_bound(exposure, cycles):
    """Uniform vector error of the symmetric product on the periodic single-neutral chart."""
    return (9 / 8) * abs(exposure)**3 / cycles**2


def regular_comparison():
    size, exposure = 24, 16
    outcomes = []
    for cycles in (32, 128, 1024):
        worst = 0.
        for j in range(size):
            for l in range(size):
                u, v = 2*pi*j/size, 2*pi*l/size
                f = 1 + np.exp(-1j*u) + np.exp(-1j*v)
                omega = band_frequency(u, v)
                target = np.cos(exposure * omega) * np.eye(2, dtype=complex)
                target += 0.5j * exposure * np.sinc(exposure * omega / pi) * np.array([[0, f], [f.conjugate(), 0]])
                delivered = np.linalg.matrix_power(routed_period(u, v, exposure / cycles), cycles)
                worst = max(worst, float(np.linalg.norm(delivered - target, ord=2)))
        bound = operator_bound(exposure, cycles)
        if worst > bound:
            raise ValueError("Physical-bond sequence exceeds its uniform product error")
        outcomes.append({"cycles": cycles, "complete_exposure": exposure, "operator_error_over_all_modes":
                         round(worst, 8), "rigorous_upper_bound": bound})
    return {"period": size, "momentum_blocks": size**2, "comparisons": outcomes}


def report():
    return {"physical_routes": archive_routes(), "periodic_matching_schedule": regular_comparison()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = report()
    if args.verify:
        if not matches(OUT, data):
            raise SystemExit("Different port compilation or product error")
        print("Verified the routed physical gateway columns and symmetric matching spectrum.")
    else:
        print(json.dumps(data, indent=2))
