"""One guide, an early reflection control, and a causal return on the same copy."""

import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from ..row_26 import past_price as r

OUT = Path(__file__).with_suffix(".json")
DEN = r.SIZE * r.NORM
ZERO = np.diag([1, 0, 0])
SCALE = 10**10


def replace(x, site, tag):
    others = r.marginal(x, [j for j in range(6) if j != site])
    y = np.kron(tag, others).reshape((3,) * 12)
    return np.moveaxis(y, (0, 6), (site, site + 6)).reshape(x.shape)


def read(x, site, tag):
    return float(np.trace(tag @ r.marginal(x, [site])).real)


def response(x, tag, home=0):
    """Outgoing pass and raw home retain-minus-erase. Home columns scaled by 3."""
    away = 5 - home
    packet = replace(x, home, tag)
    rows = []
    for t in range(2, 7):
        packet = r.step(packet, t % 2)
        if t not in (4, 6):
            continue
        # Keep every correlation in one branch. Drop just the far site in the other.
        diff = 3 * packet - replace(packet, away, np.eye(3))
        for j in range(1, 6):
            diff = r.step(diff, (t + j) % 2)
        early = read(diff, home, tag)
        diff = r.step(diff, 0)
        rows.append([read(packet, away, tag), early, read(diff, home, tag)])
    for i in (1, 0):
        packet = r.step(packet, i)
    return np.array(rows), read(packet, away, tag)


def gain(steps=10):
    """Unit traceless return, with each of the five other holders freshly blank."""
    x = np.kron(np.eye(243), 3 * ZERO - np.eye(3))
    result = []
    for t in range(steps):
        x = r.step(x, (1 + t) % 2)
        result.append(F(read(x, 0, ZERO)) / (2 * 243))
    return result


def reference():
    """The uniform tag average needs only four representatives on the bare modes."""
    weights = np.array(list(map(float, r.s.reference()[0])))
    modes = r.s.modes()
    x = (modes * weights[:3]) @ modes.conj().T + weights[3] * np.eye(729) / 729
    tags = [*np.eye(3), np.ones(3) / np.sqrt(3)]
    values, late = zip(*(response(x, np.outer(v, v)) for v in tags), strict=True)
    return (
        (sum(values[:3]) + 9 * values[3]) / (12 * np.array([1, 3, 3])),
        (sum(late[:3]) + 9 * late[3]) / 12,
    )


def relay(p, q):
    """Probability of returning the initial letter on independent occupied copies."""
    return p * q + (1 - p) * (1 - q) / 2


def report():
    base, late = reference()
    slopes, delayed = response(r.witness(), ZERO)
    gains = gain()
    result = {}
    for stop, (incoming, before, raw), row in zip((5, 7), base, slopes, strict=True):
        assert abs(before) < 1e-12 and row[1] == 0
        one = F(row[0]) / DEN
        dirty = F(row[2]) / (3 * DEN)
        cleared = gains[5] * one
        result[str(stop)] = dict(
            home_stop=stop + 6,
            reference_scaled=np.rint(
                np.array([incoming, raw, (incoming - 1 / 3) * float(gains[5])]) * SCALE
            )
            .astype(int)
            .tolist(),
            slopes_from_288=list(map(str, [one, dirty, cleared])),
            slopes_from_480=list(map(str, [-one, -dirty, -cleared])),
        )
    p = base[1, 0]
    dp, dq = F(slopes[1, 0]) / DEN, F(delayed) / DEN
    ordered = (dp * (3 * late - 1) - dq * (3 * p - 1)) / 2
    return dict(
        release="20261203-electric-seams-v1",
        seed=2026120113,
        level=4,
        manifest_sha256=r.act.MANIFEST,
        holders=r.act.HOLDERS,
        launch=2,
        reference_scale=SCALE,
        columns=["arrival", "raw", "cleared"],
        perturbation_limit="1/400",
        return_gains_ages_1_to_10=list(map(str, gains)),
        remote_stops=result,
        fresh_relay=dict(
            passes_scaled=np.rint(np.array([p, late]) * SCALE).astype(int).tolist(),
            slopes_from_288=[str(dp), str(dq)],
            first_home_pass_scaled=round(relay(p, p) * SCALE),
            first_change_at_limit=str(-3 * dp**2 / (2 * 400**2)),
            first_then_late_slope_scaled=round(ordered * SCALE),
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
