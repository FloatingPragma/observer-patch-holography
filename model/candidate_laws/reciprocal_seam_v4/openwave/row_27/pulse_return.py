"""Two first-return histories on one signed D path. Every launch counts."""

from functools import cache
import json
from pathlib import Path

import numpy as np

from ..row_26 import fair_markers as f
from ..row_26 import single_stop as solo

OUT = Path(__file__).with_suffix(".json")
CODE = ((),) + tuple((i,) for i in range(f.s.SIZE))
HOME, RELAY = 12, 13  # D1542, D1543
N = len(CODE)


def episode(state, colour, phase):
    """Keep only contributions with the relay hit, then the first sender hit."""
    if colour:
        state = f.exchange(state, HOME, colour)
    state = f.answer(f.visit(state, 1), RELAY, True)
    assert all(w.count(3) == 1 for w in state)
    state = f.visit(state, 2)
    assert not f.answer(state, HOME, True)
    state = {w: phase * a if w[RELAY] == 3 else a for w, a in state.items()}
    state = f.visit(state, 3)
    early = f.answer(state, HOME, True)
    state = f.visit(f.answer(state, HOME, False), 4)
    assert not f.answer(state, HOME, True)
    return early, f.answer(f.visit(state, 5), HOME, True)


def advance(state, index, clear=True):
    if clear:
        state = f.exchange(state, HOME, 1)
    for t in range(4 + 2 * index, 7):
        state = f.visit(state, t)
    return state


@cache
def effects(first, second):
    one = np.zeros((2, N, N), complex)
    both = np.zeros((2, 2, N, N), complex)
    for a in (1, 2):
        for i, state in enumerate(episode(f.columns(CODE), a, first)):
            one[i] += f.effect(state, N) / 2
            ready = advance(state, i)
            assert all(3 not in w for w in ready)
            for b in (1, 2):
                for j, final in enumerate(episode(ready, b, second)):
                    both[i, j] += f.effect(final, N) / 4
    return one, both


def missing_second(clear):
    # Both earliest replies reported despite omitting the second send?
    total = np.zeros((N, N), complex)
    for a in (1, 2):
        early = episode(f.columns(CODE), a, 1)[0]
        repeat = episode(advance(early, 0, clear), None, 1)[0]
        total += f.effect(repeat, N) / 2
    return total


def source(shift, stop):
    if shift is None:
        return np.diag([1.0] + [0.0] * (N - 1)), 0.0
    k, g = solo.d.source(1 / 80, ((shift, 1),))
    packet = solo.packet(k, g, stop)
    stamp = solo.d.marks.ORIGIN + stop / solo.d.N
    energy = solo.decode(solo.measure(packet), stamp)[1]
    start = solo.d.TAP - HOME
    region = packet[:, start : start + f.s.SIZE]
    rho = np.zeros((N, N), complex)
    rho[1:, 1:] = region.T @ region.conj() / (1 + np.vdot(packet, packet).real)
    rho[0, 0] = 1 - np.trace(rho).real
    return rho, float(energy)


def rates(op, rho):
    return np.einsum("...ij,ji->...", op, rho).real


def comparison(phase, rho, fresh):
    one, both = effects(phase, phase)
    joint = rates(both, rho)
    skew = joint[0, 1] - joint[1, 0]
    return dict(
        first=rates(one, rho).tolist(),
        second_fresh=rates(one, fresh).tolist(),
        joint=joint.tolist(),
        failure=float(1 - joint.sum()),
        skew=float(skew),
        mean_spacing_if_both=float(6 + 2 * skew / joint.sum()),
    )


def report():
    rows = []
    false_hit = missing_second(False)
    for shift in (None, 0, 6):
        rho, energy = source(shift, 360)
        fresh, _ = source(shift, 363)
        rows.append(
            dict(
                shift=shift,
                energy=energy,
                positive_i=comparison(1j, rho, fresh),
                negative_i=comparison(-1j, rho, fresh),
                untouched=comparison(1, rho, fresh),
                uncleared_false_prompt=float(rates(false_hit, rho)),
            )
        )
    return dict(
        guide="D",
        home=1542,
        relay=1543,
        start_sweep=360,
        emissions=[0, 6],
        outward=[1, 7],
        returns=[[3, 5], [9, 11]],
        order=["prompt", "late"],
        trials=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
