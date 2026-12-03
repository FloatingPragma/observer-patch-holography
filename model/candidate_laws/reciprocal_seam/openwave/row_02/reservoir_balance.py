"""Compare particle and hole readings relative to two native reservoir stocks.

Use every strict formation on the four complete spheres in the pre-electric archive.
Orient each seam from its incoming vacancy to its incoming double. On replicas,
compare the signed weak readings to those two incoming local charge references,
and collect the existing site and enrolled-bond work meters at the birth rank.
Reflect every reservoir load (0 ↔ 2) and interchange the two weak tags. Check
the amplitude-level intertwiner on the entire seven-stock write, the electrical
reader on each stock, and the complete two-meter outputs including refusals.
Holding the external material fixed when reflecting the selected pair is a
separate control. A mismatch on any word rejects the corresponding symmetry.

A second control prices every load by the same increment. It tests whether
all closed work readings, including signed particle and hole comparisons,
determine how the measured pair cost splits between the two changes. All
costs are in native weight half-units. No physical energy scale is supplied.

On the same cuts consider every ordered choice of a second enrolled neighbor
at either end. Require distinct compensators of observed load one and exactly
one enrolled edge across the two switch pairs, the forming seam. Swap whole
stocks against the compensators using separate existing weights initially at
two half-units. Compare neither, either and both switches in both orders. The
site apparatus predicts zero mixed weight gain and the bond apparatus minus
one half-unit. Test flipped loads, boundary refusals and return strokes. Count
every candidate and retain the selection failures and all mixed-gain outcomes.
"""

import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam_history.source import archived_run_bytes
from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from ..row_01.regional_moments import calibrated_turns
from ..row_04.free_meter import effects
from .coasting import swap_test
from ...thermal_probes.work.work_probe import (
    INITIAL_WEIGHT, MAX_WEIGHT, before, instrument, observed, require, step, trial,
)

HERE = Path(__file__).resolve().parent
STOCK_REFLECTION = (DOUBLE, 1, 2, 3, WEAK_DOWN, WEAK_UP, VACANT)
MODELS = ("site", "bond")


def reflect_write(image, odd_coin=True, strict_phase=True):
    reflected = {}
    for (coin, contrast, left, right), amplitude in image.items():
        key = (coin ^ (abs(contrast) % 2 if odd_coin else 0), -contrast,
               STOCK_REFLECTION[left], STOCK_REFLECTION[right])
        reflected[key] = -amplitude if strict_phase and abs(contrast) == 2 else amplitude
    return reflected


def stock_readings():
    _, _, charge = calibrated_turns()
    weak_code = (VACANT, WEAK_UP, WEAK_DOWN, DOUBLE)
    require(all(charge[STOCK_REFLECTION[s]] + charge[s] == -3 for s in weak_code),
            "Weak charge increments do not reflect")
    multiplicities = Counter(charge)
    require(multiplicities[min(charge)] != multiplicities[max(charge)],
            "The endpoint multiplicity obstruction disappeared")
    wrong_coin = wrong_phase = 0
    for a, b in product(range(len(LOADS)), repeat=2):
        image = charged_write(a, b)
        target = charged_write(STOCK_REFLECTION[a], STOCK_REFLECTION[b])
        require(reflect_write(image) == target and reflect_write(target) == image,
                "A written column fails amplitude-level load reflection")
        require(sum(value**2 for value in image.values()) == 1 and
                all(charge[x] + charge[y] == charge[a] + charge[b]
                    for _, _, x, y in image), "Image changed total charge or norm")
        wrong_coin += reflect_write(image, odd_coin=False) != target
        wrong_phase += reflect_write(image, strict_phase=False) != target
    require(wrong_coin > 0 and wrong_phase > 0, "Incomplete lifting controls passed")
    # This equal coherent input has fixed total load and electrical charge.
    # The correctly and incorrectly lifted images have opposite relative phase.
    proper, control = Counter(), Counter()
    for a, b in ((VACANT, DOUBLE), (WEAK_UP, WEAK_DOWN)):
        image = charged_write(a, b)
        proper.update(reflect_write(image))
        control.update(reflect_write(image, strict_phase=False))
    overlap = sum(proper[k] * control[k] for k in proper) / 2
    require(overlap == 0, "Omitting the strict phase survived a coherent control")
    increments = Counter()
    meter = list(effects())[2]  # The published Z reader retains minus, outside and plus.
    require(all(np.array_equal(a, np.diag(np.diag(a))) for a in meter),
            "Published Z reader is no longer diagonal in the stock basis")
    z_readings = sp.zeros(3)
    for (_, _, x, y), amplitude in charged_write(VACANT, DOUBLE).items():
        increments[charge[x] - charge[VACANT], charge[y] - charge[DOUBLE]] += amplitude**2
        for i, j in product(range(3), repeat=2):
            probability = meter[i][x, x] * meter[j][y, y]
            require(probability in (0, 1), "Z apparatus is not sharp on this output")
            z_readings[i, j] += amplitude**2 * int(probability)
    require(increments == {(-3, 3): sp.S.Half, (0, 0): sp.S.Half},
            "Wrong signed birth increments relative to the two incoming stocks")
    require(z_readings == sp.Matrix([[0, 0, sp.S.Half], [0, 0, 0], [sp.S.Half, 0, 0]]),
            "Full weak Z reading disagrees with the source")
    return dict(columns=len(LOADS)**2, wrong_coin_columns=wrong_coin,
                wrong_strict_phase_columns=wrong_phase, coherent_control_overlap=str(overlap),
                charge_in_thirds=charge, z_joint_minus_outside_plus=[
                    list(map(str, row)) for row in z_readings.tolist()], relative_increments_in_thirds=[
                    [*k, str(v)] for k, v in sorted(increments.items())])


def reflected_history(history):
    @cache
    def reflected(node):
        initial, final, events = history(node)
        return (2 - initial, 2 - final,
                [(r, b, 2 - q, 2 - p, strict) for r, b, q, p, strict in events])
    return reflected


def weighted_swap(left, right, weight, energy, model):
    """Lift a sharp-load stroke to a permutation of the two full stocks."""
    incoming = LOADS[left], LOADS[right]
    changed = energy(incoming, model) - energy(incoming[::-1], model)
    if 0 <= weight + changed <= MAX_WEIGHT:
        return right, left, weight + changed
    return left, right, weight


def verify_stock_switch():
    require(swap_test() == len(LOADS)**2, "Unweighted whole-stock swap changed")
    # Each endpoint has at most two further enrolled neighbors. A missing
    # neighbor contributes the same zero bond cost as a unit-load neighbor.
    cases = 0
    for outside in product(range(3), repeat=4):
        def energy(q, model):
            if model == "site":
                return sum((n - 1)**2 for n in q)
            return int({q[0], q[1]} == {0, 2}) + sum(
                {q[i // 2], ext} == {0, 2} for i, ext in enumerate(outside))

        for model in MODELS:
            for left, right, w in product(range(len(LOADS)), range(len(LOADS)), range(MAX_WEIGHT + 1)):
                next_left, next_right, next_w = weighted_swap(left, right, w, energy, model)
                require(weighted_swap(next_left, next_right, next_w, energy, model) == (left, right, w),
                        "A full-stock weighted swap loses information")
                require(step((LOADS[left], LOADS[right]), w, "swap", energy, model) ==
                        ((LOADS[next_left], LOADS[next_right]), next_w),
                        "Full-stock permutation changes the sharp-load work readout")
                cases += 1
    return cases


def reversed_pairs(loads):
    return loads[2:] + loads[:2]


def switch(loads, weights, which, energy, model):
    require(which in (0, 1) and len(weights) == 2 and len(loads) == 4,
            "A two-switch fixture requires four stocks and two weights")
    if which == 0:
        new, weight = step(loads, weights[0], "swap", energy, model)
        return new, (weight, weights[1])
    right, weight = step(reversed_pairs(loads), weights[1], "swap",
                         lambda q, m: energy(reversed_pairs(q), m), model)
    return reversed_pairs(right), (weights[0], weight)


def switched_panel(loads, energy, model, reserve=INITIAL_WEIGHT):
    require(model in MODELS and 0 <= reserve <= MAX_WEIGHT and
            loads in ((0, 1, 2, 1), (2, 1, 0, 1)), "Unregistered four-arm setting")
    weights = (reserve, reserve)
    gains = {}
    pointers = {}
    refused = 0
    for word in ((), (0,), (1,), (0, 1), (1, 0)):
        state, reading = loads, weights
        for stroke in word:
            previous = state
            state, reading = switch(state, reading, stroke, energy, model)
            refused += state == previous
        require(sum(state) == sum(loads) and
                energy(state, model) + sum(reading) == energy(loads, model) + sum(weights),
                "A compensated swap changed the total load or lost weight")
        gains[word] = sum(reading) - sum(weights)
        pointers[word] = (state, reading)
        for stroke in reversed(word):
            state, reading = switch(state, reading, stroke, energy, model)
        require((state, reading) == (loads, weights), "Compensators failed to return")
    mixed = gains[0, 1] - gains[0,] - gains[1,] + gains[()]
    if reserve == INITIAL_WEIGHT:
        target = loads[1], loads[0], loads[3], loads[2]
        require(refused == 0 and pointers[0, 1][0] == pointers[1, 0][0] == target,
                "An admitted fixture failed to move both stocks")
        p, q = pointers[0, 1][1], pointers[1, 0][1]
        require((p[0] - q[0], p[1] - q[1]) == (-mixed, mixed),
                "Order-dependent allocations do not reproduce the mixed work")
    return mixed, refused, pointers


def four_sites(history, peers, rank, vacant, double, counters):
    left = sorted(peers[vacant] - {double})
    right = sorted(peers[double] - {vacant})
    for c, e in product(left, right):
        if c == e:
            counters["same_compensator"] += 1
        elif before(history, c, rank) != 1 or before(history, e, rank) != 1:
            counters["nonunit_compensator"] += 1
        elif e in peers[vacant] or c in peers[double] or e in peers[c]:
            counters["additional_cross_edge"] += 1
        else:
            counters["eligible"] += 1
            yield (vacant, c, double, e)


def archive_panel(spec, expected_hash):
    archive = archived_run_bytes(spec["archive"])
    require(sha256(archive).hexdigest() == spec["archive_sha256"] == expected_hash,
            "Different complete sphere archive")
    with np.load(BytesIO(archive), allow_pickle=False) as data:
        rows, graph = data["primary_rows"], data["neighbors"]
    history = observed(lambda i: (list(map(int, graph[i])), rows[i]))
    mirror = reflected_history(history)
    peers = [{b for _, b, _, _, _ in history(i)[2]} for i in range(len(rows))]
    births = sorted((rank, i, b) for i in range(len(rows))
                    for rank, b, q, _, strict in history(i)[2] if strict and q == 0)
    gains, fixtures, outputs, refused = Counter(), Counter(), Counter(), Counter()
    witness = None
    covered = 0
    for rank, v, d in births:
        require((before(history, v, rank), before(history, d, rank)) == (0, 2),
                "The local references differ from the recorded birth")
        direct = instrument(history, (v, d), rank)
        globally_flipped = instrument(mirror, (d, v), rank)
        endpoints_flipped = instrument(history, (d, v), rank)
        pair = {}
        for model in MODELS:
            for reserve in range(MAX_WEIGHT + 1):
                normal = trial((0, 2), ("repair",), direct, model, reserve)
                require(normal == trial((0, 2), ("repair",), globally_flipped, model, reserve),
                        "A load-reflected replica changed a work reading")
                shifted = lambda q, m: direct(q, m) + 2 * sum(q)
                require(normal == trial((0, 2), ("repair",), shifted, model, reserve),
                        "Common chemical potential changed a closed comparison")
                refused[model] += normal["final_loads"] == (0, 2)
            original = trial((0, 2), ("repair",), direct, model)
            local = trial((0, 2), ("repair",), endpoints_flipped, model)
            pair[model] = (original["weight_half_units"][-1] - INITIAL_WEIGHT,
                           local["weight_half_units"][-1] - INITIAL_WEIGHT)
        require(pair["site"] == (2, 2), "Site meter failed its native calibration")
        gains[pair["bond"]] += 1
        had_fixture = False
        for nodes in four_sites(history, peers, rank, v, d, fixtures):
            had_fixture = True
            example = {}
            for model in MODELS:
                energy = instrument(history, nodes, rank)
                flip_energy = instrument(mirror, nodes, rank)
                for reserve in (0, INITIAL_WEIGHT, MAX_WEIGHT):
                    mixed, holds, pointers = switched_panel((0, 1, 2, 1), energy, model, reserve)
                    flipped, flip_holds, flip_pointers = switched_panel((2, 1, 0, 1), flip_energy, model, reserve)
                    require((mixed, holds) == (flipped, flip_holds) and all(
                        flip_pointers[word] == (tuple(2 - q for q in state), weights)
                        for word, (state, weights) in pointers.items()),
                        "Reflected switch or a boundary hold changed its reading")
                    outputs[model, reserve, mixed, holds] += 1
                    if reserve == INITIAL_WEIGHT:
                        require(mixed == (0 if model == "site" else -1),
                                "Mixed work did not isolate the forming seam")
                        example[model] = {"/".join(map(str, word)) or "sham": list(weights)
                                          for word, (_, weights) in pointers.items()}
            if witness is None:
                witness = dict(rank=rank, nodes=list(nodes), final_weights=example)
        covered += had_fixture
    return dict(level=spec["level"], archive_sha256=expected_hash, strict_births=len(births),
                direct_refused_across_all_reserves=dict(sorted(refused.items())),
                bond_gain_global_and_local_reflection=[
                    [normal, local, n] for (normal, local), n in sorted(gains.items())],
                births_with_fixture=covered, fixture_selection=dict(sorted(fixtures.items())),
                four_arm_outputs_model_reserve_mixed_gain_refused_strokes_count=[
                    [*reading, n] for reading, n in sorted(outputs.items())], first_fixture=witness)


def run():
    registered = json.loads((HERE / "load-work.json").read_text())["levels"]
    manifest = json.loads(archived_run_bytes("manifest.json"))["runs"]
    require([s["level"] for s in registered] == [s["level"] for s in manifest] == [1, 2, 3, 4],
            "Incomplete sphere domain")
    return dict(stock_readings=stock_readings(), weighted_stock_switch_basis_checks=verify_stock_switch(), levels=[
        archive_panel(spec, row["archive_sha256"]) for spec, row in zip(manifest, registered, strict=True)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    actual = run()
    if args.verify:
        require(json.dumps(actual, indent=2) + "\n" == (HERE / "reservoir-balance.json").read_text(),
                "Reservoir balance receipt differs")
    else:
        print(json.dumps(actual, indent=2))
