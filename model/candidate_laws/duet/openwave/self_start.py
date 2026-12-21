"""A native mixer and clock return on a lone signed load, with a ground input."""

from copy import deepcopy
import json
from math import acos, log, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)


def query(law, home):
    peer = {0: 4, 6: 16}[home]
    trial = deepcopy(law)
    _, readings = trial.compare(event(trial, (home, peer), 0, "reserve"), Branch((0, 0)))
    return next(r["probabilities"][0] for r in readings if r["home"] == home)


def calibrate(law, home):
    p = []
    for level in (0, 1):
        trial = deepcopy(law)
        trial.hands[home] = E[:, level]
        p.append(query(trial, home))
    return p


def generate(graph, sign, mode):
    loads = np.ones(20, int)
    loads[0] = 1 + sign
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = E[:, 4]
    law.hands[0] = E[:, 0]
    transfer = int(sign < 0)
    reverse = mode == "reverse"
    op = event(law, (0, 6), transfer if reverse else 1 - transfer)
    # In the first-transfer arm, retain the old home's native phase-4
    # report. Its hand remains in the equal-price upper block until reversal.
    draw = Branch((0, 0, 2, 4) if reverse else (0, 0))
    before = deepcopy(law) if reverse else None
    row, replies = law.compare(op, draw)
    weight = replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
    assert row["outcome"] == "odd"
    if reverse:
        assert row["after"]["load"] == [1, 1 + sign] and replies[-1]["home"] == 0
        # The work read of the old home's pure upper-sector input is
        # scalar. Retain every work answer, and this one phase tag.
        weight *= replies[-1]["probabilities"][4]
        assert abs(np.vdot(law.hands[0], E[:, 4])) > 0.999999
        for work in (0, 1):
            control = deepcopy(before)
            _, q = control.compare(op, Branch((0, 0, work, 4)))
            np.testing.assert_allclose(
                q[-1]["probabilities"], replies[-1]["probabilities"], atol=1e-12, rtol=0
            )
            np.testing.assert_allclose(
                abs(np.vdot(control.hands[0], law.hands[0])), 1, atol=1e-12, rtol=0
            )
    else:
        assert row["before"] == row["after"] and len(replies) == 2
    holder = 6 if reverse else 0
    q0, q1 = calibrate(law, holder)
    ready_after_mix = query(law, holder)
    a = (q1 - ready_after_mix) / (q1 - q0)
    v = law.hands[holder]
    np.testing.assert_allclose(a, abs(v[0]) ** 2, atol=1e-12, rtol=0)
    return law, op, row, weight, holder, a, [q0, q1], ready_after_mix


def continue_branch(law, sign, holder, word):
    helper = 16 if holder == 6 else 1
    ready_weight = 1.0
    marks = []
    receipts = []
    settings = []
    for symbol in word:
        price2 = int(law.reserve2[holder])
        if symbol == "F":
            assert holder == 0
            op = event(law, (holder, helper), 1, "reserve")
            draw = (0, 0)
        elif symbol == "T":
            op = event(law, (holder, helper), int(sign > 0))
            draw = (0, 0)
        else:
            assert symbol in "RW"
            op = event(law, (holder, helper), 0)
            draw = (int(symbol == "W"), 1)
        row, replies = law.compare(op, Branch(draw))
        if symbol == "F":
            assert row["outcome"] == "transferred"
        elif symbol == "T":
            assert row["outcome"] == "odd" and row["before"] == row["after"]
        else:
            assert row["outcome"] == "waiting" and row["before"] == row["after"]
        ready_weight *= replies[0]["probabilities"][draw[0]] * replies[1]["probabilities"][draw[1]]
        marks.append([price2, symbol != "W"])
        settings.append(op)
        receipts.append(row)
    destination = 6 - holder
    price2 = int(law.reserve2[holder])
    op = event(law, (0, 6), int(sign < 0) if holder == 0 else int(sign > 0))
    row, replies = law.compare(op, Branch((0, 0)))
    assert row["outcome"] == "odd" and law.load[destination] == 1 + sign
    assert [r["home"] for r in replies[2:]] == [holder, holder]
    ready_weight *= replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
    marks.append([price2, True])
    settings.append(op)
    receipts.append(row)
    ready = query(law, destination)
    final_cal = calibrate(law, destination)
    return dict(
        weight=float(ready_weight),
        ready=ready,
        calibration=final_cal,
        marks=marks,
        receiver=destination,
        receiver_price2=int(law.reserve2[destination]),
        signed_load=int(law.load[destination] - 1),
        receipts=receipts,
    ), settings


def setting_probability(law, settings):
    remaining = set()
    weight = 1.0
    for op in reversed(settings):
        remaining.update(law.actors(op))
        weight *= (duet.OFFER_WEIGHTS[0 if op.kind == "load" else 2] / 60) / float(touch(law, remaining))
    return weight


def response(graph, sign, mode, word):
    law, first, initial, initial_weight, holder, a, calibration, after_mix = generate(graph, sign, mode)
    # The predicted postmix ray comes from the declared native port on
    # the sharp input, with its population checked by the local meter.
    v = duet.pulse(initial["port"], initial["angle"]) @ E[:, 0]
    np.testing.assert_allclose(abs(np.vdot(v, law.hands[holder])), 1, atol=1e-12, rtol=0)
    # No coherent input at release. These two sharp components are the
    # externally erased reference of the actual postmix carrier.
    components = [np.r_[v[0], np.zeros(4)], np.r_[0, v[1:]]]
    component_weights = [a, 1 - a]
    np.testing.assert_allclose(
        component_weights, [np.linalg.norm(w) ** 2 for w in components], atol=1e-12, rtol=0
    )
    native, settings = continue_branch(deepcopy(law), sign, holder, word)
    trials = []
    for part, weight in zip(components, component_weights, strict=True):
        arm = deepcopy(law)
        arm.hands[holder] = part / np.linalg.norm(part)
        controlled, _ = continue_branch(arm, sign, holder, word)
        trials.append(controlled)
    weights = np.array([w * r["weight"] for w, r in zip(component_weights, trials, strict=True)])
    erased = float(np.dot(weights, [row["ready"] for row in trials]) / weights.sum())
    # Prior selected readiness probabilities can distinguish the erased
    # histories when an additional port turn mixes the sectors.
    tick_gap = log(calibration[1] / calibration[0])
    np.testing.assert_allclose(tick_gap, duet.BETA, atol=1e-12, rtol=0)
    result = dict(
        word=word,
        holder=holder,
        mixing_receipt=initial,
        calibrated_ground=a,
        mixed_ready=after_mix,
        sharp_calibration=calibration,
        gap=tick_gap,
        postmix_ready_ticks=sum(ok for _, ok in native["marks"]),
        native=native,
        erased_ready=erased,
        erased_detector_weight=float(weights.sum()),
        probability_per_release=setting_probability(law, [first, *settings])
        * initial_weight
        * native["weight"],
    )
    delta = native["calibration"][0] - native["calibration"][1]
    result["ready_score_per_release"] = result["probability_per_release"] * native["ready"]
    result["erased_probability_per_release"] = (
        setting_probability(law, [first, *settings]) * initial_weight * float(weights.sum())
    )
    result["erased_ready_score_per_release"] = result["erased_probability_per_release"] * erased
    result["mixing_probability_given_first_setting"] = initial_weight
    if "T" not in word:
        np.testing.assert_allclose(native["weight"], weights.sum(), atol=1e-12, rtol=0)
        # The final opposite load setting is the inverse mixer on the
        # direct path, or another copy of it on the reverse path.
        last = native["receipts"][-1]
        turn = duet.pulse(last["port"], last["angle"])
        if holder == 6:
            turn = turn.conj().T
        coefficients = [(turn @ (w / np.linalg.norm(w)))[0] for w in components]
        fractions = weights / weights.sum()
        amplitude = (
            2 * sqrt(float(fractions[0] * fractions[1])) * np.conj(coefficients[0]) * coefficients[1]
        )
        n = result["postmix_ready_ticks"]
        predicted = erased + delta * float(np.real(amplitude * np.exp(-1j * n * tick_gap)))
        np.testing.assert_allclose(native["ready"], predicted, atol=1e-12, rtol=0)
        result["predicted_ready"] = predicted
        if mode != "reverse":
            np.testing.assert_allclose(amplitude.imag, 0, atol=1e-12, rtol=0)
            cosine = (native["ready"] - erased) / (delta * amplitude.real)
            np.testing.assert_allclose(cosine, np.cos(n * tick_gap), atol=1e-10, rtol=0)
            result["inferred_phase_magnitude"] = acos(cosine)
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    cases = []
    for sign in (1, -1):
        direct = [
            response(graph, sign, "direct", word)
            for word in ("", "R", "RR", "RRRR", "W", "RW", "WR", "T")
        ]
        assert abs(direct[1]["native"]["ready"] - direct[-1]["native"]["ready"]) > 1e-5
        funded = response(graph, sign, "funded", "F")
        returned = response(graph, sign, "reverse", "R")
        assert funded["native"]["receiver_price2"] == returned["native"]["receiver_price2"] == 38
        assert funded["postmix_ready_ticks"] == returned["postmix_ready_ticks"] == 2
        assert funded["native"]["receipts"][-1]["before"]["electric"] == [0]
        assert returned["native"]["receipts"][-1]["after"]["electric"] == [0]
        cases.append(dict(sign=sign, direct=direct, same_price=[funded, returned]))
    return dict(cases=cases)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Self-start receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
