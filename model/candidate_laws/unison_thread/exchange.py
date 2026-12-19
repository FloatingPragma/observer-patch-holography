"""Directional exchange predictions on actual paired Thread release settings."""

import json
from math import fsum, log
import numpy as np

from . import collision as c, run


def meter(x, v, h):
    """Port H at sender, both incident rays expressed in sender frame."""
    overlap = np.vdot(v, x)
    slope = 2 * (1j * overlap.conjugate() * np.vdot(v, h @ x)).real
    diff = (np.vdot(x, h @ x) - np.vdot(v, h @ v)).real
    turned = (np.outer(x, v) - 1j * np.outer(v, x)) / np.sqrt(2)
    change = (np.vdot(turned, h @ turned) - np.vdot(x, h @ x)).real
    np.testing.assert_allclose(change, (slope - diff) / 2, rtol=0, atol=c.PAD)
    return np.array([slope, change, -diff / 2])


def forecasts(arms, detectors):
    """Rows are direct, exchanged, positive turn and negative turn. --,-+,+-,++."""
    amplitude = np.einsum("ni,nik->nk", detectors.conj(), arms)
    local = np.einsum("nia,nib->nab", arms.conj(), arms)
    plus = np.einsum("na,nb->nab", amplitude.conj(), amplitude)
    effects = np.stack((local - plus, plus), axis=1)
    joint = (effects[0, :, None] * effects[1, None, :]).reshape(4, 2, 2)
    direct, swapped = joint.diagonal(axis1=1, axis2=2).real.T
    avg = (direct + swapped) / 2
    cross = joint[:, 0, 1].imag
    return np.stack((direct, swapped, avg + cross, avg - cross))


def read(receiver, old):
    info, tape, hands, seals = run.receive(c.KEY, receiver, run.HERE / "phase")
    assert all(s["active_sha256"] == old["active"] for s in seals)
    pairs = c.meetings(info, tape, receiver == 1279, include_arms=True)
    stats = []
    for row, check in zip(pairs, old["contacts"], strict=True):
        for k in ("t", "edge", "meeting", "slot", "origin", "release"):
            assert row[k] == check[k]
        j = np.array(row["release"])
        actual = hands[row["t"] - 1, j]
        assert actual.tolist() == check["sign"] and (abs(actual) == 1).all()
        idx = 2 * int(actual[0] > 0) + int(actual[1] > 0)
        x, v, port = row["incident"]
        g = meter(x, v, c.ports.H[port])
        q = forecasts(row["arms"], c.TEST[j % 2])
        for k, arm in enumerate(("direct", "swap")):
            a, b = check[arm]
            ref = np.kron([1 - a, a], [1 - b, b])
            np.testing.assert_allclose(q[k], ref, rtol=0, atol=c.PAD)
        np.testing.assert_allclose(q.sum(axis=1), 1, atol=c.PAD, rtol=0)
        np.testing.assert_allclose(q[0] + q[1], q[2] + q[3], atol=1e-12, rtol=0)
        assert q.min() >= -c.PAD
        stats.append((g, q, idx))
    return tuple(np.array(col) for col in zip(*stats, strict=True))


def report():
    src = run.HERE / "collision.json"
    old = json.loads(src.read_bytes())
    one, two = (read(home, old) for home in (0, 1279))
    error = max(float(np.max(abs(a - b))) for a, b in zip(one, two, strict=True))
    if error > c.PAD:
        raise ValueError("inconsistent deliveries")
    g, q, idx = one
    assert len(g) == 157
    taken = q[np.arange(len(q)), :, idx]
    if taken.min() <= c.PAD:
        raise ValueError("unresolved observed probability")
    tv = abs(q[:, 2] - q[:, 3]).sum(axis=1) / 2

    def compare(k):
        def ratio(pad):
            return fsum(map(log, (taken[:, 0] + pad) / (taken[:, k] - pad)))

        return dict(actual=ratio(0), low=ratio(-c.PAD), high=ratio(c.PAD))

    return dict(
        plan=run.booking.digest(run.HERE / "EXCHANGE_PLAN.md"),
        collision=run.booking.digest(src),
        active=old["active"],
        pairs=len(g),
        error=error,
        padding=c.PAD,
        tv=dict(
            mean=float(tv.mean()),
            maximum=float(tv.max()),
            above=int((tv > c.PAD).sum()),
        ),
        log_direct_over_positive=compare(2),
        log_direct_over_negative=compare(3),
        predicted_only=dict(
            mean_absolute_slope=float(abs(g[:, 0]).mean()),
            mean_absolute_change_positive=float(abs(g[:, 1]).mean()),
            mean_absolute_change_unread_slope=float(abs(g[:, 2]).mean()),
            slope_identity_error=float(abs(g[:, 0] / 2 - g[:, 1] + g[:, 2]).max()),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
