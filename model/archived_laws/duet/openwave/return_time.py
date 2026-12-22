"""First refund timed independently by the departing and receiving homes."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import cycle
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ID = np.eye(4)
TRACE = np.eye(2).ravel()


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def channel(a):
    return np.kron(a, a.conj())


def settings(sim):
    union = touch(sim, {0, 6})
    single = touch(sim, {0})
    assert single == touch(sim, {6}) == F(11, 80) and union == F(5, 24)
    one = 1 - single / union
    shared = 1 - 2 * one
    load = F(str(law.OFFER_WEIGHTS[0])) / 60 / union
    return tuple(map(float, (one, shared, load)))


def audit(sim, op, basis, hold, ready, d):
    """Check the instrument on both inputs spanning the active plane at 6."""
    start = np.kron(sim.hands[0, :, None], basis)
    branches, row = pair_branches(sim, op)
    assert row["before"] == row["after"]
    actual = (branches[0, 0] @ start).reshape(5, 5, 2)
    predicted = d * channel(hold @ ready)
    check(sum(channel(basis.conj().T @ a) for a in actual), predicted)
    back = event(sim, (0, 6), 1 - op.choice)
    branches, row = pair_branches(sim, back)
    assert row["after"]["reserve2"] == [7, 7] and row["after"]["load"][1] == 1
    hits = [k @ start for key, k in branches.items() if key[:2] == (0, 0)]
    check(sum(k.conj().T @ k for k in hits), d * ready.conj().T @ ready)


def from_timings(values, roots):
    """Recover the four poles from timing probabilities alone, with a one-tick shift."""
    indices = 10 * np.add.outer(np.arange(4), np.arange(4))
    base = values[indices]
    assert 1e6 < np.linalg.cond(base) < 1e7
    shift = np.linalg.solve(base, values[indices + 1])
    for z in np.linalg.eigvals(shift):
        assert min(abs(roots - z)) < 1e-7
    forecast = [(base @ np.linalg.matrix_power(shift, k))[0, 0] for k in range(101)]
    check(forecast, values)
    return dict(
        inputs={str(i + 1): float(values[i]) for i in range(62) if i % 10 <= 1},
        held_tick_75=float(forecast[74]),
    )


def modes(step, hit, rho):
    """Check visible coefficients for return at n, using powers n - 1."""
    roots, vectors = np.linalg.eig(step)
    coeff = hit @ vectors * np.linalg.solve(vectors, rho)
    a, b = np.argmin(roots.imag), np.argmax(roots.imag)
    c, e = sorted(set(range(4)) - {a, b}, key=lambda i: roots[i].real)
    check([roots[a], coeff[a]], [roots[b].conjugate(), coeff[b].conjugate()])
    check([roots[c].imag, roots[e].imag], 0)
    assert roots[b].imag > 0.05 and min(abs(coeff)) > 0.0005 and max(abs(roots)) < 1
    state = rho
    values = []
    for k in range(101):
        values.append(float((hit @ state).real))
        check(coeff @ (roots**k), values[-1])
        state = step @ state
    return dict(
        angle=float(np.angle(roots[b])),
        modulus=float(abs(roots[b])),
        cosine=float(2 * coeff[b].real),
        sine=float(-2 * coeff[b].imag),
        real_terms=[[float(roots[i].real), float(coeff[i].real)] for i in (c, e)],
        timing_reconstruction=from_timings(np.asarray(values), roots),
    )


def timing(weights, d, ready, wait, hold, rho, resolve=False):
    """x counts 0's ticks and y counts 6's. All waits remain in the sum."""
    one, both, v = weights
    r, w, h = map(channel, (ready, wait, hold))
    end = v * d * TRACE @ r

    def continuing(x, y):
        a = 1 - d + d * x
        b = w + y * r
        return one * (a * ID + b) + both * a * b + v * d * x * y * (h - 2 * ID) @ r

    def generating(x, y):
        return x * y * end @ np.linalg.solve(ID - continuing(x, y), rho)

    all_steps = continuing(1, 1)
    check(generating(1, 1), 1)
    visits = np.linalg.solve(ID - all_steps, rho)
    joint_one = end @ np.linalg.solve(ID - continuing(0, 0), rho)
    result = dict(both_one=float(joint_one.real))
    hazard = v * d / (one + both)
    for home in (0, 6):
        miss = continuing(0, 1) if home == 0 else continuing(1, 0)
        until = np.linalg.inv(ID - miss)
        step = (all_steps - miss) @ until
        hit = end @ until
        check(TRACE @ step + hit, TRACE)
        mean = TRACE @ np.linalg.solve(ID - step, rho)
        check(mean, TRACE @ (ID - miss) @ visits)
        if home == 6:
            check(hit, hazard * TRACE)
        check(
            hit @ np.linalg.solve(ID - step / 2, rho) / 2,
            generating(0.5, 1) if home == 0 else generating(1, 0.5),
        )
        survival = {
            n: float((TRACE @ np.linalg.matrix_power(step, n) @ rho).real)
            for n in (1, 10, 20, 35)
        }
        assert 0 < joint_one.real < 1 - survival[1]
        result[str(home)] = dict(
            mean=float(mean.real),
            by_tick={str(n): 1 - s for n, s in survival.items()},
            static_mixture_excess=survival[10] ** 2 - survival[20],
        )
        if home == 0 and resolve:
            assert result["0"]["static_mixture_excess"] > 0.00018
            result["0"]["modes"] = modes(step, hit, rho)
    return result


def panel(graph, sign):
    sim, op, launch, turn = cycle.launch(graph, sign)
    cycle.isolate(sim, op)
    weights = settings(sim)
    rates, (r, w) = sim.readiness_amplitudes(sim.store_levels(6))
    d = cycle.binary(sim, cycle.BASIS[4], 0)
    check(rates[3:], d)
    basis = np.eye(5, dtype=complex)[:, :2]
    basis[1:, 1] = turn[1:, 0] / np.linalg.norm(turn[1:, 0])
    # One common score basis makes the two launch turns complex conjugates.
    reduced = basis.conj().T @ turn @ basis
    phase = np.diag([1, np.exp(0.5j * np.angle(reduced[1, 0] / reduced[0, 1]))])
    symmetric = phase.conj().T @ reduced @ phase
    check(symmetric, symmetric.T)
    opposite = law.pulse(sim.mesh.port[op.index], (1 - 2 * op.choice) * np.pi / 6)
    check(opposite @ basis @ phase, basis @ phase @ symmetric.conj())
    hold = basis.conj().T @ turn.conj().T @ basis
    check(basis @ hold, turn.conj().T @ basis)
    ready, wait = np.diag(r[:2]), np.diag(w[:2])
    check(np.diag(r) @ basis, basis @ ready)
    check(np.diag(w) @ basis, basis @ wait)
    audit(sim, op, basis, hold, ready, d)
    rho = cycle.density(basis.conj().T @ sim.hands[6]).ravel()
    native = timing(weights, d, ready, wait, hold, rho, True)
    controls = {}
    for label, filt, state in (
        ("erased", ready, rho * TRACE),
        ("no_phase", abs(ready), rho),
        ("reversed", ready.conj(), rho),
    ):
        test = timing(weights, d, filt, wait, hold, state)
        check(test["0"]["by_tick"]["1"], native["0"]["by_tick"]["1"])
        assert same(test["6"], native["6"])
        controls[label] = test["0"]

    # Repeat the launch with a D traveller. All later D polarizations have
    # identical readiness. Verify both allowed turns preserve this block.
    upper = cycle.opening(graph, sign)
    upper.hands[0] = cycle.BASIS[4]
    input_ray = np.kron(*upper.hands[[0, 6]])
    launch_maps, _ = pair_branches(upper, op)
    upper_tag = sum(
        np.linalg.norm(k @ input_ray) ** 2
        for key, k in launch_maps.items()
        if key[:2] == (0, 0) and key[-1] == 4
    )
    row, answers = upper.compare(op, Branch((0, 0, 2, 4)))
    assert row["outcome"] == "odd" and answers[-1]["answer"] == 4
    chance = weights[2] * np.prod([a["probabilities"][0] for a in answers[:2]])
    chance *= answers[-1]["probabilities"][4]
    check(chance, weights[2] * upper_tag)
    check(chance, launch * np.exp(law.BETA * law.GAMMA))
    check(turn @ law.DOUBLET, law.DOUBLET @ turn)
    check(np.linalg.norm(upper.hands[6, 3:]), 1)
    control = timing(
        weights,
        d,
        np.diag(r[3:]),
        np.diag(w[3:]),
        turn[3:, 3:].conj().T,
        cycle.density(upper.hands[6, 3:]).ravel(),
    )
    assert same(control["0"], control["6"]) and same(control["6"], native["6"])
    return dict(
        sign=sign,
        weights=list(weights),
        launch_T=launch,
        launch_D=float(chance),
        T=native,
        D=control,
        T_controls_at_0=controls,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    arms = [panel(graph, s) for s in (1, -1)]
    for here, other in (arms, arms[::-1]):
        controls = here["T_controls_at_0"]
        for field in ("mean", "by_tick", "static_mixture_excess"):
            assert same(controls["reversed"][field], other["T"]["0"][field])
        assert same(controls["no_phase"], other["T_controls_at_0"]["no_phase"])
    return dict(panels=arms)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("First refund timing changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
