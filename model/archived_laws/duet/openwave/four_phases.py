"""Read two gaps at home and two on the travelling sign in one matched experiment."""

from copy import deepcopy
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import central, current, dual_clock, home_effect, home_phase

RECEIPT = Path(__file__).with_suffix(".json")
READERS = [(6, 0), (6, 1), (4, 1), (4, 0)]
KEEP = home_effect.KEEP
HELD = sorted(set(range(20)) - set(KEEP))
ARMS = {"baseline": [], "home_waits": [(1, 0)] * 3, "traveller_waits": [(0, 1)] * 3}
PAIR = (0, 1)


def check(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def prefix(graph, inserts):
    sim = central.opening(graph)
    pairs = []
    weight = 1.0
    for _ in range(2):
        prob, _ = home_phase.question(sim, PAIR, 0, (0, 0), "odd")
        pairs.append(PAIR)
        weight *= prob
    prob, tags = home_phase.question(sim, PAIR, 1, (0, 0, 2, 0), "odd")
    check(tags[-2]["probabilities"], np.array([2, 2, 11]) / 15)
    weight *= prob * tags[-1]["probabilities"][0]
    pairs.append(PAIR)
    prob, _ = home_phase.question(sim, (0, 6), 1, (0, 0), "quiet")
    weight *= prob
    pairs.append((0, 6))
    for mask in inserts:
        prob, _ = home_phase.question(sim, PAIR, 0, mask, "waiting")
        weight *= prob
        pairs.append(PAIR)
    assert sim.reserve2[:2].tolist() == [6, 6]
    return sim, pairs, weight


def refund(sim, reader):
    """Read all five tags. Work acts on the home hand only after the return."""
    home, bit = reader
    chance, _ = home_phase.question(sim, (0, home), bit, (0, 0), "quiet")
    tags = np.zeros(5)
    states = []
    for work in range(3):
        # Every positive outcome leaves a known sharp spectator at 1.
        for tag in range(5) if work == 0 else (0,):
            trial = deepcopy(sim)
            returned, reports = home_phase.question(
                trial, PAIR, 0, (0, 0, work, tag), "odd"
            )
            assert trial.reserve2[:2].tolist() == [7, 7]
            if tag == 0:
                tags += (
                    returned
                    * reports[-2]["probabilities"][work]
                    * np.array(reports[-1]["probabilities"])
                )
            if work == 0:
                states.append(trial)
    return chance * tags, states


def visibilities(z):
    assert min(z[:3]) > 0
    contrast = z[3::2] + 1j * z[4::2]
    vis = contrast / [2 * sqrt(z[i] * z[j]) for i, j in dual_clock.PAIRS]
    check(abs(vis), 1, tol=2e-9)
    return vis[:2]


def theory(home):
    """Measure a calibration on supplied reference rays at the input of the reader."""
    u = law.pulse(0, pi / 6) @ (np.eye(5)[0] + np.eye(5)[3])
    basis = [u * (law.GROUP == g) for g in (0, 1, 3)]
    basis = [v / np.linalg.norm(v) for v in basis]

    def measure(v):
        rows = []
        for setting in READERS:
            probe = deepcopy(home)
            probe.hands[0] = v
            h, bit = setting
            prob, marks = home_phase.question(probe, (0, h), bit, (0, 0), "quiet")
            # Remove the upper peer and the travelling sign, each measured
            # before the corresponding success selection.
            peer = marks[1]["probabilities"][0]
            rates = np.zeros(5)
            for work in range(3):
                ready, marked = home_phase.question(
                    deepcopy(probe), PAIR, 0, (0, 0, work), "odd"
                )
                rates += (
                    prob
                    / peer
                    * ready
                    / marked[1]["probabilities"][0]
                    * marked[-2]["probabilities"][work]
                    * np.array(marked[-1]["probabilities"])
                )
            rows.extend(rates)
        return np.array(rows)

    columns = [measure(ray) for ray in basis]
    for i, j in dual_clock.PAIRS:
        centre = (columns[i] + columns[j]) / 2
        columns.extend(
            measure((basis[i] + c * basis[j]) / sqrt(2)) - centre for c in (1, 1j)
        )
    return np.stack(columns, axis=1)


def read_traveller(state, tag, pairs, matrix, reference, gaps, link, ticks):
    p, q, middle = [exp((g - 3.5) / 16) for g in (0, law.GAMMA, 1)]
    rates, corrections, offers = [], [], []
    for port, bit, _ in dual_clock.READERS:
        row, _ = home_phase.suffix(deepcopy(state), pairs, port, bit)
        if tag in (1, 2):
            n = 2 + int(port == 1)
            ratio = (1 - middle) * middle**n / ((1 - q) * q**n)
        else:
            ratio = home_phase.spectator_factor(tag, port, p, q)
        corrections.extend([ratio] * 5)
        rates.extend(row)
        # Include two final address markers, summing every answer. This
        # fixes the prefix selection across every analyser setting.
        suffix = [PAIR, (0, current.PEER[port]), PAIR, (1, 2), PAIR, (0, 4), (0, 6)]
        offers.append(home_phase.proposals(state, pairs + suffix))
    assert len(set(offers)) == 1
    raw = np.array(rates)
    corrected = raw / np.array(corrections)
    keep = dual_clock.KEEP
    z = np.linalg.solve(matrix[keep], corrected[keep])
    check(z[:3].sum(), 1)
    phases = visibilities(z) / reference * np.exp(-1j * np.array([0, link]))
    check(phases, np.exp(-1j * gaps * ticks))
    predicted = dual_clock.predict(
        matrix, z[:3], reference, 1, *gaps, link, extra=ticks - 4
    )
    check(predicted / corrected, 1, tol=1e-8)
    return (
        offers[0],
        phases,
        raw,
        max(abs(predicted[dual_clock.HELD] / corrected[dual_clock.HELD] - 1)),
    )


def arm(graph, inserts, home_matrix, matrix, traveller_reference, gaps, link):
    sim, pairs, weight = prefix(graph, inserts)
    ticks = 4 + sum(1 - w for _, w in inserts)
    home_ticks = sum(1 - w for w, _ in inserts)
    offers, differences, outcomes, travel, home = [], [], [], [], []
    full = []
    for setting in READERS:
        tags, states = refund(deepcopy(sim), setting)
        assert min(tags) > 0
        home.extend(tags)
        path = pairs + [(0, setting[0]), PAIR]
        for tag, state in enumerate(states):
            offer, phases, rates, error = read_traveller(
                state, tag, path, matrix, traveller_reference, gaps, link, ticks
            )
            offers.append(offer)
            differences.append(error)
            travel.append(np.angle(phases))
            outcomes.append(weight * tags[tag] * rates[dual_clock.HELD] * offer)
            full.append((weight * tags[tag] * rates * offer).tolist())
    assert len(set(offers)) == 1
    check(np.array(travel) - np.array(travel[0]), 0)
    assert max(differences) < 1e-8
    joint = np.array(home)
    # No normalization on the success of the individual settings.
    z = np.linalg.solve(home_matrix[KEEP], joint[KEEP])
    angles = visibilities(z)
    check((home_matrix @ z) / joint, 1, tol=1e-8)
    return (
        angles,
        z,
        dict(
            home_window=home_ticks,
            home_trip=home_ticks + 3,
            traveller_trip=ticks - 3,
            proposal=offers[0],
            prefix_given_proposals=weight,
            all_home_rates=joint.tolist(),
            final_rates_per_opening=full,
            traveller_angles=travel[0].tolist(),
            checked_by_tag=len(travel),
            held_traveller_answers=len(travel) * len(dual_clock.HELD),
            smallest_held_rate=float(np.min(outcomes)),
            largest_held_rate=float(np.max(outcomes)),
            held_example_per_opening=float(outcomes[0][0]),
            smallest_home_coherence=float(min(abs(z[3::2] + 1j * z[4::2]))),
        ),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    cal = dual_clock.verify()
    matrix = np.array(cal["calibration_matrix"])
    reference, _, _ = dual_clock.read(graph, matrix, False, 0)
    gaps = np.array([cal["low"], cal["high"]])
    home = theory(prefix(graph, [])[0])
    check(home, home_effect.certified(), 2e-13)
    assert np.linalg.norm(np.linalg.inv(home[KEEP]), np.inf) < 200
    panels = {}
    for name, inserts in ARMS.items():
        angles, z, panel = arm(
            graph, inserts, home, matrix, reference, gaps, cal["link"]
        )
        if not inserts:
            baseline = angles
        measured = angles / baseline
        elapsed = panel["home_window"]
        check(measured, np.exp(-1j * gaps * elapsed), tol=2e-9)
        observations = np.array(panel["all_home_rates"])
        prediction = dual_clock.predict(
            home, z[:3], baseline, 0, *gaps, 0, extra=elapsed
        )
        rival = dual_clock.predict(
            home, z[:3], baseline, 0, *gaps, 0, extra=elapsed + 1
        )
        check(prediction / observations, 1, tol=1e-8)
        index = 15  # 0–4, setting 0, refund tag 0 on all three preparations
        assert index in HELD
        panel.update(
            home_angles=np.angle(measured).tolist(),
            withheld=index,
            measured=float(observations[index]),
            predicted=float(prediction[index]),
            one_more=float(rival[index]),
        )
        assert abs(panel["measured"] - panel["one_more"]) > 1e-6
        panels[name] = panel
    return dict(keep=KEEP, held=HELD, calibration=home.tolist(), panels=panels)


def verify():
    result = collect()
    saved = json.loads(RECEIPT.read_text())
    if not same(result, saved):
        raise ValueError("The two home frequencies changed")
    for key, arm in result["panels"].items():
        for field in (
            "proposal",
            "prefix_given_proposals",
            "smallest_held_rate",
            "largest_held_rate",
            "held_example_per_opening",
            "all_home_rates",
            "final_rates_per_opening",
        ):
            np.testing.assert_allclose(
                arm[field], saved["panels"][key][field], atol=0, rtol=1e-10
            )
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
