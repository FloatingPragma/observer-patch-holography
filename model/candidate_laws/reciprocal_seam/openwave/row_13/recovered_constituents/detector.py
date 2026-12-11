"""Resolve the three pairs with returning native exchanges and signed cut readings."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ....particles.standard_model.quark_channels import sheet
from ..released_field.complete_sphere import MANIFESTS, Meter, enrollment, require
from .measure import HERE


def returned_exchange(input_stocks, path):
    state = input_stocks.copy()
    forward = list(zip(path, path[1:]))
    tour = forward + forward[:-1][::-1]
    fields = {tuple(sorted(edge)): 0 for edge in forward}
    for a, b in tour:
        edge = tuple(sorted((a, b)))
        sign = 1 if (a, b) == edge else -1
        term = swap_term(state[a], state[b], sign * fields[edge])
        require(term.amplitude == 1 and term.collar is None, "Exchange arm")
        state[a], state[b] = term.left, term.right
        fields[edge] = sign * term.flux
    return state, fields


def weak_control(graph, stocks, mothers, cuts):
    # One additional neutral upper at the up-charge centre leaves every original
    # electric flux admissible. All other material is prepared identically.
    upper = next(c for c in mothers if stocks[c] == 0)
    lower = next(c for c in mothers if stocks[c] == 5)
    source = stocks.copy()
    source[upper] = 4
    require(
        np.array_equal(
            np.array(CHARGE_THIRDS)[source], np.array(CHARGE_THIRDS)[stocks]
        ),
        "All initial signed fields must match",
    )
    route = nx.shortest_path(graph, upper, lower)
    end, flux = returned_exchange(source, route)
    expectation = source.copy()
    expectation[upper], expectation[lower] = source[lower], source[upper]
    require(np.array_equal(end, expectation), "Whole weak exchange")
    increments = {i: 0 for i in graph}
    for (a, b), q in flux.items():
        increments[a] += q
        increments[b] -= q
    require(
        all(
            increments[i] == CHARGE_THIRDS[end[i]] - CHARGE_THIRDS[source[i]]
            for i in graph
        ),
        "All weak exchange currents match the endpoint owners",
    )
    restored, inverse_flux = returned_exchange(end, route)
    require(
        np.array_equal(restored, source)
        and all(flux[e] == -inverse_flux[e] for e in flux),
        "Weak inverse",
    )
    return {
        "initial_up_centre": upper,
        "initial_down_centre": lower,
        "path": route,
        "absolute_site_charges_identical_with_neutral_upper_added": True,
        "cut_raw_thirds_after_booked_exchange": [
            v + increments[c] for c, v in zip(mothers, cuts, strict=True)
        ],
        "net_facing_pulse_along_path_from_initial_upper_raw": int(increments[upper]),
    }


def weak_reader():
    gates, _, _, _ = sheet()
    probs = np.abs(gates[:, 4, 3]) ** 2
    require(
        np.allclose(1 - probs, np.abs(gates[:, 4, 4]) ** 2, atol=1e-13, rtol=0)
        and np.allclose(1 - probs, np.abs(gates[:, 3, 3]) ** 2, atol=1e-13, rtol=0),
        "Calibrated upper and lower port powers",
    )
    return {
        "vacant_centre_elastic_probability": 1,
        "one_weak_centre_elastic_probability_by_port": [
            round(float(x), 12) for x in 1 - probs
        ],
        "monitor": "Return to the original weak label under each isolated registered port pulse.",
    }


def antenna(graph, m, pack, source, spectator, label):
    centres = set(pack["centres"])
    removed = source["missing_colours"]
    mothers = source["mothers"]
    pairs = [sorted(set(graph[c]) - {i}) for c, i in zip(mothers, removed, strict=True)]
    tips = [i for pair in pairs for i in pair]
    input_stock = np.zeros(len(graph), dtype=int)
    for c in centres:
        input_stock[c] = 5
        for pos, i in enumerate(sorted(graph[c])):
            input_stock[i] = pos + 1
    input_stock[removed] = 0
    input_stock[source["missing_weaks"]] = 0
    if spectator is not None:
        input_stock[spectator] = 5
    q = np.array(CHARGE_THIRDS)[input_stock]
    potential = m.exact @ q
    flow = {
        (a, b): Fraction(int(potential[a] - potential[b]), m.den)
        for a in graph
        for b in graph[a]
    }
    require(
        all(sum(flow[a, b] for b in graph[a]) == q[a] for a in graph),
        "Owner Gauss reading",
    )
    require(
        sum(f * f for f in flow.values()) / 36 == Fraction(source["absolute_work"]),
        "Measured work",
    )
    negative = set(np.flatnonzero(q == -3))
    inward = [
        flow[a, b]
        for a in graph
        if a not in negative
        for b in graph[a]
        if b in negative
    ]
    off_cut = [flow[a, b] for a, b in graph.edges if (a in negative) == (b in negative)]
    k = len(negative)
    other_work = sum(v * v for v in off_cut)
    defect_work = sum((v - 1) ** 2 for v in inward)
    missing_pins = 3 * k - len(inward)
    require(sum(inward) == 3 * k and missing_pins >= 0, "Trivalent negative cut")
    require(
        18 * Fraction(source["absolute_work"]) - 3 * k
        == other_work + defect_work + missing_pins,
        "Exact arbitrary-inventory screening decomposition",
    )
    cuts = []
    for c, pair in zip(mothers, pairs, strict=True):
        region = {c, *pair}
        read = sum(flow[a, b] for a in region for b in graph[a] if b not in region)
        require(read == (-1 if input_stock[c] else 2), "Signed three-owner seam cut")
        cuts.append(int(read))
    stocks = [0, 1, 2, 3, 5]
    for a, b in product(stocks, repeat=2):
        (term,) = repair_terms(a, b)
        require(
            (term.left, term.right, term.flux, term.amplitude, term.collar)
            == (a, b, 0, 1, None),
            "Release preserves every material basis arm",
        )
    eps = np.zeros((3, 3, 3), int)
    for i in range(3):
        eps[i, (i + 1) % 3, (i + 2) % 3] = 1
        eps[i, (i + 2) % 3, (i + 1) % 3] = -1
    coupled = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps)
    words = [tuple(word) for word in np.argwhere(coupled != 0)]
    norm = int(np.vdot(coupled, coupled))
    results = []
    for i, j in combinations(range(6), 2):
        route = nx.shortest_path(graph, tips[i], tips[j])
        moment = 0
        for word in words:
            start = input_stock.copy()
            start[tips] = np.array(word) + 1
            state, fields = returned_exchange(start, route)
            expected = start.copy()
            expected[tips[i]], expected[tips[j]] = start[tips[j]], start[tips[i]]
            require(
                np.array_equal(state, expected) and not any(fields.values()),
                "Receiver, gateway or signed return",
            )
            returned = tuple(state[tips] - 1)
            moment += int(coupled[word]) * int(coupled[returned])
        p = Fraction(norm - moment, 2 * norm)
        # A balanced comparison of idle and returned histories reads the odd port.
        seed = sha256(f"{MANIFESTS['level1']}/{label}/{i}/{j}".encode()).digest()
        n = 2**17
        hits = int(
            np.random.Generator(
                np.random.PCG64(int.from_bytes(seed[:16], "big"))
            ).binomial(n, float(p))
        )
        results.append(
            {
                "stock_positions": [i, j],
                "owners": [tips[i], tips[j]],
                "return_path": route,
                "odd_probability": str(p),
                "simulated_odd_returns": hits,
                "simulated_copies": n,
            }
        )
    return {
        "mother_observers": mothers,
        "retained_colour_pairs": pairs,
        "raw_facing_cut_sums": cuts,
        "signed_weak_units": str(Fraction(sum(cuts), 3)),
        "word_arms": len(words),
        "absolute_free_electric_work": source["absolute_work"],
        "screening_floor": {
            "lower_weak_stocks": k,
            "inward_boundary_size": len(inward),
            "inward_sum_raw": int(sum(inward)),
            "global_floor": str(Fraction(k, 6)),
            "off_cut_squared": str(other_work),
            "inward_deviation_squared": str(defect_work),
            "unused_boundary_capacity": missing_pins,
        },
        "odd_port_comparisons": results,
        "charge_matched_weak_centre_control": weak_control(
            graph, input_stock, mothers, cuts
        ),
    }


def run(archive):
    graph = enrollment(archive)
    m = Meter(graph)
    measures = json.loads((HERE / "readings.json").read_bytes())
    out = {}
    for label, pack in measures["packings"].items():
        tests = {}
        for kind, cases in pack["comparisons"].items():
            # The first vacant spectator by owner number is fixed independently of energy.
            key = (
                "neutral" if kind == "neutral" else str(min(pack["vacant_spectators"]))
            )
            result = cases[key]["star_envelopes"]["joined"]
            s = None if key == "neutral" else int(key)
            tests[kind] = antenna(graph, m, pack, result, s, f"{label}/{kind}")
        out[label] = tests
    require(swap_term(0, 1).flux == 1, "Facing change on unequal-charge exchange")
    require(
        any(t.left != 0 or t.right != 6 for t in repair_terms(0, 6)),
        "Release control with actual strict repair",
    )
    return {
        "release": measures["release"],
        "level1_manifest_sha256": MANIFESTS["level1"],
        "flux_control_vacancy_colour_booked_raw": 1,
        "strict_vacancy_double_changes_material": True,
        "sources": out,
        "weak_port_calibration": weak_reader(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = json.loads(json.dumps(run(args.archive)))
    path = HERE / "native-detector.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(path.read_bytes()), "Native detector changed")
    print(
        {
            key: {
                arm: [x["raw_facing_cut_sums"], x["retained_colour_pairs"]]
                for arm, x in tab.items()
            }
            for key, tab in data["sources"].items()
        }
    )
