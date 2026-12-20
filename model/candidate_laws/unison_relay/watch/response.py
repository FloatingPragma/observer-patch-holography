"""Predict electric and loop differences from previously delivered contact words."""

import json
import numpy as np
from ...unison_loom import balance
from ...unison_reply import front, packet
from . import round_runs


def predict(info, lab, k):
    """No closing reading, hand or later word in this computation."""
    mesh = front.field.layout(info)
    C = balance.loops(info, balance.design(info)[0])
    f = front._gains(mesh, front._words(info)[:k], lab[:k])
    angle = np.zeros(30)
    velocity = np.zeros(30)
    for gain in f:
        ring = angle @ C
        velocity += gain - 0.48 * C @ (np.sin(ring / 3) + np.sin(ring / 2))
        angle += velocity / 3
    ring = angle @ C
    loop = np.column_stack(
        [
            3 * np.cos(ring / 3),
            3 * np.sin(ring / 3),
            2 * np.cos(ring / 2),
            -2 * np.sin(ring / 2),
        ]
    )
    return f[-1], loop


def inspect(arm, reference, k, receiver):
    i, t, _ = arm
    j, u, _ = reference
    for x in (t, u):
        np.testing.assert_allclose(
            abs(x["lo"][0] - x["hi"][0]), 2 * np.pi * np.sqrt(12), atol=1.0e-11, rtol=0
        )
    f, loop = predict(i, t["lab"], k)
    g, other = predict(j, u["lab"], k)
    electric = f - g
    diff = loop - other
    incident = round_runs.belt.base.INCIDENT[receiver]
    corners = i["faces"][receiver]
    # Only after prediction, use the two synchronized noise streams.
    close = t["close"][k - 1] - u["close"][k - 1]
    midpoint = sum(t[ch][k] - u[ch][k] for ch in ("lo", "hi")) / 2
    same = t["rate"][k - 1] - u["rate"][k - 1]
    later = t["rate"][k] - u["rate"][k]
    for seen, want in (
        (close, electric),
        (midpoint, electric),
        (same, np.zeros_like(same)),
        (later, diff),
    ):
        np.testing.assert_allclose(seen, want, atol=1e-10, rtol=0)

    def active(x):
        return np.flatnonzero(abs(x) > 1e-10).tolist()

    return dict(
        write=k,
        receiver=receiver,
        incident=incident,
        corners=corners,
        transfer_edges=active(electric),
        changed_close=active(close),
        changed_midpoint_next=active(midpoint),
        changed_rings=active(abs(same).max(axis=1)),
        changed_rings_next=active(abs(later).max(axis=1)),
        local_close=np.round(close[incident], 12).tolist(),
        local_next=np.round(later[corners], 12).tolist(),
    )


def report():
    arms = dict(round_runs.load())
    return dict(
        receipt=packet.digest(round_runs.BOOK),
        send=inspect(arms["1-0"], arms["0-0"], 2, 12),
        send_with_reply=inspect(arms["1-1"], arms["0-1"], 2, 12),
        answer=inspect(arms["1-1"], arms["1-0"], 3, 1),
        no_send=inspect(arms["0-1"], arms["0-0"], 3, 1),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
