"""Separate preparations for the one-register witness and independent receivers."""

from collections import defaultdict

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from .rule import Orbit, exchange, repair


def strict_flight(mode):
    """A first refuses a double at 16. B opens it. Repeat A and B at release."""
    if mode not in ("intact", "copy", "withdraw"):
        raise ValueError(mode)
    (refusal,) = repair(6, 0, 0, 0)
    assert not refusal.admitted
    a = refusal.term
    assert (a.left, a.right, a.flux, refusal.reserve) == (6, 0, 0, 0)
    # The record of refusal names the attempted service. No stock is consumed.
    columns = defaultdict(list)
    for x in repair(0, a.left, 3, refusal.reserve):
        t = x.term
        assert x.admitted
        pointer = 0 if mode == "intact" else x.reserve
        debit = pointer if mode == "withdraw" else 0
        columns[t.collar, pointer, debit].append(
            ((t.left, 0, t.right), (0, t.flux), x.reserve - debit, float(t.amplitude))
        )
    outputs = defaultdict(float)
    for (_, _, debit), arms in columns.items():
        p = Orbit(*arms[0][:3])
        v = np.zeros(len(p.words), complex)
        for word, fields, b, amplitude in arms:
            i = p.words.index(word)
            assert p.fields[i] == fields and p.reserve[i] == b
            v[i] += amplitude
        assert p.total + debit == 9
        for k, z in enumerate(p.gate(1) @ p.gate(0) @ v):
            if abs(z) > 1e-13:
                outputs[p.words[k], p.fields[k], int(p.reserve[k]), debit] += (
                    abs(z) ** 2
                )
    target = ((0, 4, 5), (0, 3), 0)
    return dict(
        paid_return=round(
            float(sum(v for k, v in outputs.items() if k[:3] == target)), 12
        ),
        terminal=[
            dict(
                stock_0_12_16=list(w),
                field_A_B=list(f),
                reserve_16=b,
                exported=d,
                probability=round(float(prob), 12),
            )
            for (w, f, b, d), prob in sorted(outputs.items())
        ],
    )


# Separate held bridges at the custodian, no new operation on their stocks.
# Only their current differences matter. Each load has its own compensation.
UNIT = (4, 1, 0)
EIGHT = (5, 1, -1)


def offer(b, loads):
    """Present a register sequentially. Retain the recipients for the inverse."""
    outputs = []
    for src in loads:
        x = exchange(*src, b)
        t = x.term
        out = (t.left, t.right, t.flux)
        # The gate offered is the paid whole swap, possible via two visits.
        back = exchange(*out, x.reserve)
        assert (back.term.left, back.term.right, back.term.flux, back.reserve) == (
            *src,
            b,
        )
        outputs.append(out)
        b = x.reserve
    return b, outputs


def playback(loads, waits, prices):
    """Prepare by repair, offer the reserve, wait, undo, then read both signs.

    Compare against an equal-duration reference without the wait phases.
    The register's trial phase price may differ from what the rule predicts.
    """
    columns = defaultdict(dict)
    for x in repair(0, 6, 3, 0):
        t = x.term
        b, paid = offer(x.reserve, loads)
        phase_price = t.flux**2 + sum(y[2] ** 2 for y in paid) + prices[b]
        z = complex(t.amplitude) * np.exp(-1j * waits * phase_price / PHASE_DENOMINATOR)
        columns[t.collar][t.flux] = (z, b, paid)
    # Inverse unitary returns the loads and takes both arms to the
    # strict comparison. The source relative sign is minus.
    fringe = -2 * sum(v[3][0].conjugate() * v[0][0] for v in columns.values())
    return dict(
        earned_arm_final_reserve=columns[(0, -2)][0][1],
        receiver_fields=[t[2] for t in columns[(0, -2)][0][2]],
        real=round(float(fringe.real), 12),
        imag=round(float(fringe.imag), 12),
        return_probability=round(float((1 + fringe.real) / 2), 12),
    )


def drain():
    # A one-unit receiver accepts iff it moves the colour. Its stationary
    # reference is separately fixed for each copy. Count failures too.
    out = {}
    for b in (0, 1, 7, 8, 9, 18):
        trials = []
        for loads in ((UNIT,) * 19, (EIGHT, UNIT, UNIT)):
            remain, final = offer(b, loads)
            accepted = [int(t != s) for t, s in zip(final, loads, strict=True)]
            trials.append(
                dict(moves=sum(accepted), accepted=accepted, remaining=remain)
            )
        out[str(b)] = trials
    return out


def standard():
    # Fixed-gap readings. A half-swap followed by its inverse tests two
    # adjacent reserve levels against the same one-unit field step.
    def compare(first, prices):
        t = exchange(*UNIT, first)
        assert t.admitted
        before = UNIT[2] ** 2 + prices[first]
        after = t.term.flux**2 + prices[t.reserve]
        return np.exp(-1j * (after - before) / PHASE_DENOMINATOR)

    table = np.arange(19)
    fault = table.copy()
    fault[8] += 1

    def failed(prices):
        return [k for k in range(1, 19) if abs(1 - compare(k, prices)) > 1e-10]

    return dict(adjacent_pairs=18, failed=failed(table), displaced_eight=failed(fault))


def report():
    return dict(
        direct={mode: strict_flight(mode) for mode in ("intact", "copy", "withdraw")},
        withdrawals=drain(),
        adjacent=standard(),
        waiting_12={
            name: {
                meter: playback(loads, 12, np.arange(19) * price)
                for meter, price in (("matched", 1), ("inert", 0), ("half", 0.5))
            }
            for name, loads in (
                ("strict", ()),
                ("eight", (EIGHT,)),
                ("eight_one_one", (EIGHT, UNIT, UNIT)),
            )
        },
    )
