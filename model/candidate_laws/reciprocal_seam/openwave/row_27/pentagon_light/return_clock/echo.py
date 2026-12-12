"""A shared launch applied inside both arms, then the marked reply."""

import numpy as np

from ..atlas import require
from .path import amplitude
from .readout import sample, intervals


def signed_mark(modes, signal, spacing, pulse):
    """One elementary c3 return at a time. Both arms see the same extra drive."""
    loop, d, scalar = signal
    rot = np.exp(-1j * modes.theta)

    def advance(start, arm):
        state = np.array(start, dtype=complex)
        phase = 0.0
        for t in range(14):
            kick = pulse.get(t, np.zeros_like(loop))
            if not t % spacing:
                kick = kick + arm * (-1) ** (t // spacing) * loop
            phase -= kick @ state.imag
            state = (state + kick) * rot
        return state, phase

    p, ref = advance(d, 0)
    ref += d @ p.imag
    p -= d

    def coherence(arm):
        a, w = advance(np.zeros_like(d), arm)
        return np.exp(
            1j * (w - ref + 14 * scalar)
            - (0.5 * np.linalg.norm(a) ** 2 + 0.5 * np.linalg.norm(p) ** 2)
            + np.vdot(p, a)
        )

    return np.array([coherence(arm) for arm in (0, 1, -1)])


def compare_echo(det, modes, book, table, rng):
    reports = []
    settings = 0
    shorter = next(v for v in book["charts"][0]["trials"] if v["receiver"] == 429)
    for entry in (shorter, book["shorter_arc_control"]):
        a, b = entry["source"], entry["receiver"]
        marks = det.echo(a, b)
        require(
            marks == entry["observed"] and [v["at"] for v in marks] == [6, 7, 13, 14],
            "Mark timing",
        )
        # A unit positive loop translates electric readings by a column of C.
        u, v = [modes.faces[det.faces[f]] * modes.lam / modes.factor for f in (a, b)]
        pulse = {0: u, 1: -u, 7: -v, 8: v}
        for f in (a, b):
            signal = modes.signals(det, f, -3)
            for spacing in (1, 2):
                empty = amplitude(1 + 14 // spacing, spacing, -1, modes, signal)[-1]
                np.testing.assert_allclose(
                    empty, signed_mark(modes, signal, spacing, {}), atol=1e-12, rtol=0
                )
                signed = signed_mark(modes, signal, spacing, pulse)
                changed = max(abs(signed - empty))
                require(changed > 1e-4, "No sensitivity to common drive")
                ct = sample(signed[None, :], rng)
                value, radius = intervals(ct)
                settings += ct.size
                bare = table[f][-3, spacing, -1]
                # The earlier unmarked clock series fixes the branch at the echo.
                v0 = sum(bare["echo"]) / 2
                x = float(value[0] + np.pi * round((v0 - value[0]) / np.pi))
                lo, hi = x - radius[0], x + radius[0]
                require(
                    lo <= bare["predicted_echo"] <= hi,
                    "Phase changed under common mark",
                )
                reports.append(
                    dict(
                        face=f,
                        spacing=spacing,
                        raw_change=float(changed),
                        counts=ct[0].tolist(),
                        marked_echo=[lo, hi],
                    )
                )
    return reports, settings
