"""Trace opening discrepancies individually using a second receiver's delivery.

The input contains no hand outcomes. All conditioning uses the recorded
openings and comparisons through the write that closes the path. Link
propagation uses the calibrated native connection and its numeric convention.
"""

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import connection
from ..unison_weave.law import PLUS, setup


def _tick():
    # Triplet axis fixed, its orthogonal plane slow, doublet fast.
    axis = np.outer(ports.N[1], ports.N[1])
    step = np.zeros((5, 5), complex)
    step[:3, :3] = axis + np.exp(-1j * np.pi / 6) * (np.eye(3) - axis)
    step[3:, 3:] = np.eye(2) * np.exp(-1j * np.pi * (3 + np.sqrt(5)) / 12)
    return step


def _release(origin, q, t, j, moves, ambiguous, hand):
    if not np.allclose(np.linalg.norm(hand, axis=0), 1, atol=1e-9, rtol=0):
        raise ArithmeticError("hand norm drift")
    u = hand[0] / np.sqrt(2)
    v = hand[3] * (-1j if j % 2 else 1) / np.sqrt(2)
    p, reset = map(float, abs(u + v) ** 2)
    # All subsequent operations preserve the two blocks. Dropping coherence
    # once at the last earlier changed close removes exactly this cross term.
    dephase = float(abs(u[0]) ** 2 + abs(v[0]) ** 2)
    return dict(
        origin=origin,
        q=q,
        t=t,
        j=j,
        moves=moves,
        ambiguous=ambiguous,
        p=p,
        reset=reset if moves else p,
        dephase=dephase if moves else p,
    )


def forecasts(info, tape):
    """Read one record per opening nonsingle that becomes single in repair."""
    if "seed" in info:
        raise ValueError("expected a receiver delivery")
    mesh = connection.Mesh(info)
    lo, hi = mesh.ends.T
    ports_at = setup(info)[-1]
    generators = ports.H[ports_at]
    squared = generators @ generators
    tick = _tick()
    initial = info["initial_loads"]
    n = len(initial)
    codes = sphere._codes(info).reshape(n, info["passes"], 3)
    # An entry contains the live location, the number of earlier moving
    # writes, the identity warning and two columns (intact, last reset).
    live = {
        i: (i, 0, False, np.column_stack((PLUS, PLUS)))
        for i, load in enumerate(initial)
        if load != 1
    }
    rows = []
    for r in range(info["passes"]):
        lab = tape["lab"][r]
        before = codes[:, r].astype(int) // 27
        after = codes[:, r] // 3 % 3
        delta = after - before
        low_slot = (lab[lo] == hi[:, None]).argmax(axis=1)
        high_slot = (lab[hi] == lo[:, None]).argmax(axis=1)
        gain = -delta[hi, high_slot]
        if not np.array_equal(gain, delta[lo, low_slot]):
            raise ValueError("endpoints disagree")
        edges = np.full((n, 3), -1, int)
        edges[lo, low_slot] = edges[hi, high_slot] = np.arange(len(lo))
        if (edges < 0).any():
            raise ValueError("missing appointment")
        theta = np.sqrt(connection.S) * (tape["lo"][r] - tape["hi"][r]) / 2
        if r == 0:
            # Match the connection seed exactly. The nonlinear drift can
            # amplify rounding differences over many writes.
            c = np.expm1(1j * theta)[:, None, None]
            link = np.eye(5) + c * ports.P[ports_at] + c.conj() * ports.Q[ports_at]
            electric = np.zeros_like(link)
        z = theta[:, None, None]
        pulse = np.eye(5) + 1j * np.sin(z) * generators + (np.cos(z) - 1) * squared
        continuing = {}
        for origin, (j, moves, ambiguous, hand) in live.items():
            q = int(initial[origin]) - 1
            hand = tick @ hand
            cancelled = moved = False
            slot = 0
            while slot < 3:
                edge = edges[j, slot]
                peer = int(lab[j, slot])
                lower = j < peer
                turn = pulse[edge]
                hand = (turn if lower else turn.conj().T) @ hand
                a = int(before[j, slot])
                b = int(codes[j, r, slot]) // 9 % 3
                if a != (1 if cancelled else 1 + q):
                    raise ValueError("lost opening hand")
                if not cancelled and a == b:
                    ambiguous = True
                if a + b == 2 and a != 1:
                    # Even split leaves each hand where it is. Continue
                    # through any later turns and neutral swaps this write.
                    cancelled = True
                if (a + b) % 2 and delta[j, slot]:
                    crossing = link[edge]
                    hand = (crossing if lower else crossing.conj().T) @ hand
                    moved |= not cancelled
                    j = peer
                    slot = int(high_slot[edge] if lower else low_slot[edge])
                slot += 1
            if cancelled:
                if after[j, -1] != 1 or not delta[j].any():
                    raise ValueError("release without a changed single")
                rows.append(_release(origin, q, r + 1, j, moves, ambiguous, hand))
            else:
                if moved:
                    # Only the last such replacement can affect the output.
                    hand[:, 1] = PLUS
                continuing[origin] = (j, moves + int(moved), ambiguous, hand)
        live = continuing
        if (
            sorted(j for j, *_ in live.values())
            != np.flatnonzero(after[:, -1] != 1).tolist()
        ):
            raise ValueError("unmatched discrepancy")
        if live and r + 1 < info["passes"]:
            link, electric = mesh.step(link, electric, gain)
    if len(rows) != 2 * info["strict_repairs"] or len(
        {(w["t"], w["j"]) for w in rows}
    ) != len(rows):
        raise ValueError("incomplete release census")
    return sorted(rows, key=lambda w: (w["t"], w["j"]))
