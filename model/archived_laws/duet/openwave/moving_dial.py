"""Read a signed phase step at home 1 from the next answers at home 2."""

import json
from math import asin, cos, hypot, log, pi, prod, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from .transport_clock import setting_probability, terminal_read

RECEIPT = Path(__file__).with_suffix(".json")


def check(x, y, tol=1e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def calibrate(graph):
    """Separate sharp readiness tests with single loads and no turn."""
    values = []
    for price2, level in ((37, 0), (37, 1), (37, 4), (36, 4), (38, 4)):
        sim = d.ExponentialRepair(np.ones(20, int), *graph)
        sim.reserve2[1] = price2
        sim.energy2 = sim.total()
        sim.hands[1] = np.eye(5)[level]
        _, replies = sim.compare(event(sim, (1, 5), 0), Branch((0, 1)))
        values.append(replies[0]["probabilities"][0])
    return dict(
        zip(("ground", "excited", "upper", "at_0", "at_5"), values, strict=True)
    )


def history(graph, sign, n, k, early=False, start=True):
    load = np.ones(20, int)
    load[0] += sign
    sim = d.ExponentialRepair(load, *graph)
    # At 1 the old single and arriving sign have the same price.
    sim.reserve2[1] = 37
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.eye(5)[0]
    ticks = np.zeros(20, int)
    word = []
    weight = 1.0
    bit = int(sign < 0)

    def ask(pair, choice, key, outcome):
        nonlocal weight
        op = event(sim, pair, choice)
        word.append(op)
        row, replies = sim.compare(op, Branch(key))
        assert row["outcome"] == outcome
        ticks[list(pair)] += 1 - np.array(key[:2])
        # Only the specified prefix of answers is selected. At the last
        # transfer the work and phase concern the other hand and are summed.
        weight *= prod(
            r["probabilities"][i] for r, i in zip(replies[: len(key)], key, strict=True)
        )
        if row["before"]["load"] != row["after"]["load"]:
            assert row["after"]["electric"] == [-sign]
            assert [r["home"] for r in replies[2:]] == [pair[0], pair[0]]
        else:
            assert row["before"] == row["after"]

    def taps():
        assert sim.reserve2[1] == 37
        for _ in range(n):
            ask((1, 5), 0, (0, 1), "waiting")

    ask((0, 6), 1 - bit, (0, int(not start)), "odd" if start else "waiting")
    if early:
        taps()
    ask((0, 1), bit, (0, 0, 2, 4), "odd")
    assert sim.load[1] == 1 + sign and sim.reserve2[0] == 36
    if not early:
        taps()
    for i in range(2):
        ask((0, 1), bit, (int(i >= k), 0), "odd" if i < k else "waiting")
    ask((1, 2), bit, (0, 0), "odd")
    assert sim.load[2] == 1 + sign and sim.reserve2[:3].tolist() == [36, 37, 36]
    assert ticks[[0, 1, 2, 5, 6]].tolist() == [2 + k, n + 4, 1, 0, int(start)]
    orders = [word]
    if early:
        # The n questions at 1 precede 0->1 but are disjoint from 0--6.
        orders = [word[1 : i + 1] + word[:1] + word[i + 1 :] for i in range(n + 1)]
    settings = sum(setting_probability(sim, order) for order in orders)
    chance = weight * settings
    ready = terminal_read(sim, 2)
    return dict(
        settings=settings, match=chance, ready_given_match=ready, joint=chance * ready
    )


def measure(graph, sign, rates, early=False, start=True):
    rows = [
        [history(graph, sign, n, k, early, start) for k in range(3)] for n in range(4)
    ]
    # k changes only 0's ready vs wait weights. n changes the offer
    # probability as well. Divide by the actual setting mass for each n.
    scaled = []
    for n, row in enumerate(rows):
        tap = (1 - rates["at_5"]) * rates["upper" if early else "ground"]
        peer = rates["at_0"]
        corrected = []
        for k, reading in enumerate(row):
            factor = reading["settings"] * tap**n * peer**k * (1 - peer) ** (2 - k)
            if n == k == 0:
                common = reading["match"] / factor
            corrected.append(reading["joint"] / factor / common)
        scaled.append(corrected)
    return rows, np.array(scaled)


def identify(values, ratio, angle, scale=1.0):
    diff = np.diff(values, axis=1)
    y = (diff[1:] - ratio * diff[:-1]) / sqrt(ratio) ** np.arange(3)[:, None]
    z = y[:, 0] + 1j * (cos(angle) * y[:, 0] - y[:, 1]) / sin(angle)
    if abs(z[0]) < 1e-10:
        check(z, 0)
        return None
    step = z[1] / z[0]
    check(abs(step), scale, 1e-9)
    check(z[2], step * z[1])
    bound = 2 * (1 + ratio) * hypot(1, (1 + abs(cos(angle))) / abs(sin(angle)))
    error = sum(asin(1e-8 * bound / (sqrt(ratio) ** i * abs(z[i]))) for i in (0, 1))
    return dict(
        contrast=[[float(x.real), float(x.imag)] for x in z],
        angle=round(float(np.angle(step)), 8),
        modulus=round(float(abs(step)), 8),
        angle_error_for_1e_8=round(error, 8),
        visibility=float(abs(z[0])),
        predicted_last=[float((step * z[1]).real), float((step * z[1]).imag)],
    )


def phase_controls(rates, sign, measured):
    """Independent transfer calculation. Vary only the traveller's phase at 1."""
    angle = sign * pi / 6
    axial = d.pulse(1, angle)[:3, :3]
    score = np.array([0, 1, 1])
    ratio = rates["excited"] / rates["ground"]
    projector = (axial - np.eye(3)) / (np.exp(1j * angle) - 1)
    check(projector, projector.conj().T)
    check(projector @ projector, projector)
    check(np.trace(projector), 1)
    check(projector[0], 0)
    launch = d.pulse(0, angle)[:3, 0]
    incoming = axial.conj().T @ (np.exp((0.5 - 1j) * d.BETA * score) * launch)
    turn = d.pulse(0, -angle)[:3, :3]
    meter = np.exp(d.BETA * (score - 18))

    def table(ray, phase):
        gain = np.exp((log(ratio) / 2 + 1j * phase) * score)
        normal = np.linalg.norm(gain**3 * ray) ** 2
        return np.array(
            [
                [
                    meter
                    @ abs(
                        turn
                        @ np.linalg.matrix_power(axial, k)
                        @ (gain ** (3 + n) * ray)
                    )
                    ** 2
                    / normal
                    for k in range(3)
                ]
                for n in range(4)
            ]
        )

    check(table(incoming, -d.BETA), measured)
    tests = {}
    for name, ray, phase in [
        ("deleted", incoming, 0.0),
        ("reversed", incoming, d.BETA),
        ("other_input", np.array([1j, 0.3, 1 - 1j]), -0.21),
    ]:
        result = identify(table(ray, phase), ratio, angle)
        check(result["angle"], phase, 1e-9)
        tests[name] = result["angle"]
    return tests


def panel(graph, sign, rates):
    ratio = rates["excited"] / rates["ground"]
    angle = sign * pi / 6
    rows, values = measure(graph, sign, rates)
    early, reference = measure(graph, sign, rates, early=True)
    dark, empty = measure(graph, sign, rates, start=False)
    check(reference, np.tile(values[0], (4, 1)))
    assert identify(empty, ratio, angle) is None
    result = identify(values, ratio, angle)
    check(result["angle"], -log(ratio), 1e-9)
    check(identify(values, ratio, -angle)["angle"], -result["angle"])
    shifted = identify(reference, ratio, angle, 1 / sqrt(ratio))
    check(shifted["angle"], 0, 1e-9)
    return dict(
        sign=sign,
        after=rows,
        before=early,
        no_start=dark,
        scaled=values.tolist(),
        inferred=result,
        shifted=shifted,
        phase_controls=phase_controls(rates, sign, values),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    rates = calibrate(graph)
    return dict(calibration=rates, panels=[panel(graph, s, rates) for s in (1, -1)])


def verify():
    result = collect()
    recorded = json.loads(RECEIPT.read_text())
    if not same(result, recorded):
        raise ValueError("Signed phase reconstruction changed")
    # Tiny unconditional yields require relative checks as well.
    for arm, old in zip(result["panels"], recorded["panels"], strict=True):
        for mode in ("after", "before", "no_start"):
            for rows, baseline in zip(arm[mode], old[mode], strict=True):
                for row, original in zip(rows, baseline, strict=True):
                    for key in ("settings", "match", "joint"):
                        check(row[key] / original[key], 1)
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
