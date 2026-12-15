"""Two interventions and two local answers on the 24-holder guide."""

from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from . import shell_events as s

OUT = Path(__file__).with_suffix(".json")
SENDER = s.START + 3
LOTTERY = ((1, 1), (1, 2), (2, 1), (2, 2))
CODE = ((),) + tuple((s.START + j,) for j in range(4))


def columns(code):
    result = {}
    for taps, v in zip(code, np.eye(len(code), dtype=complex), strict=True):
        word = bytearray([1] * s.SIZE)
        for i in taps:
            word[i] = 2
        result[bytes(word)] = v
    return result


def visit(state, count):
    """Exact dyadic turns on every populated word, including stalled markers."""
    for i in range((count - 1) % 2, s.SIZE - 1, 2):
        after = {}
        for word, value in state.items():
            if word[i] == word[i + 1]:
                after[word] = value
                continue
            other = word[:i] + word[i : i + 2][::-1] + word[i + 2 :]
            after[word] = after.get(word, 0) + (0.5 - 0.5j) * value
            after[other] = after.get(other, 0) + (0.5 + 0.5j) * value
        state = after
    return state


def exchange(state, holder, name):
    table = bytes.maketrans(bytes((name, 3)), bytes((3, name)))
    return {
        w[:holder] + w[holder : holder + 1].translate(table) + w[holder + 1 :]: v
        for w, v in state.items()
    }


def answer(state, holder, hit):
    return {w: v for w, v in state.items() if (w[holder] == 3) == hit}


def effect(state, dimension):
    if not state:
        return np.zeros((dimension, dimension), complex)
    v = np.array(list(state.values()))
    return v.conj().T @ v


@lru_cache(None)
def replay(distance, pair, *, remove=True, code=CODE, require_two=False):
    """Effects in 00,01,10,11 order. A zero second name omits its injection."""
    if distance not in s.DISTANCES:
        raise ValueError("outside tested guide window")
    end = SENDER + distance
    states = [columns(code)]
    for count in range(1, distance + 4):
        states = [visit(v, count) for v in states]
        if count in (1, 3):
            name = pair[count // 2]
            if name:
                states = [exchange(v, SENDER, name) for v in states]
        if count < distance + 1:
            assert not answer(states[0], end, True)
        if count == distance + 1:
            base = states[0]
            hit = answer(base, end, True)
            states = [
                answer(base, end, False),
                exchange(hit, end, 1) if remove else hit,
            ]
        elif distance + 1 < count < distance + 3 and remove:
            assert not answer(states[1], end, True)
            if require_two:
                # Extra diagnostic only on fresh copies.
                states[1] = {w: v for w, v in states[1].items() if w[end] == 2}
    return np.array(
        [
            effect(answer(v, end, hit), len(code))
            for v in states
            for hit in (False, True)
        ]
    )


def pooled(distance, lottery=LOTTERY, **kw):
    return sum(replay(distance, pair, **kw) for pair in lottery) / len(lottery)


def trial(distance):
    counts = pooled(distance)
    q = counts[3, 0, 0].real
    skip = pooled(distance, remove=False)
    rows = {}
    for label, profile in s.ARMS.items():
        v = np.r_[1, profile] / np.sqrt(2)
        rates = np.einsum("i,kij,j->k", v.conj(), counts, v).real
        rows[label] = np.round(rates, 12).tolist()
    return {
        "receiver": SENDER + distance,
        "visits": [1 + distance, 3 + distance],
        "fair_blank_joint": str(Fraction(q)),
        "three_pair_blank_joint": str(
            Fraction(sum(replay(distance, p)[3, 0, 0].real for p in LOTTERY[:3])) / 3
        ),
        "no_removal_blank_joint": str(Fraction(skip[3, 0, 0].real)),
        "fair_outcomes_00_01_10_11": rows,
    }


def receipt():
    return {
        "scope": "Supplied 24-holder colour guide, binary receiver reports, no proper time or event density.",
        "sender": SENDER,
        "injections": [1, 3],
        "code": [list(taps) for taps in CODE],
        "trials": [trial(d) for d in s.DISTANCES],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
