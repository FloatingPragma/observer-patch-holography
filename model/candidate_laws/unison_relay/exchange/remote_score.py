"""Predict the remote local waveform and first free departure at 14."""

import json
from math import log, sqrt

import numpy as np
from scipy.stats import binom, norm

from ...unison_loom import balance
from ...unison_reply import front, packet
from ..echo import clock
from . import acquire as a, remote, steer

EDGES, OUT, PEERS = a.EDGES[1], a.OUT[1], a.NEIGHBORS[1]
DIRECTION = np.array([-1, 1, 0, 0])


def template(info):
    """Unit-source decoder. Only the public incidence and the scheduled input enter."""
    corners = info["faces"][14]
    if set(corners) & (set(info["faces"][1]) | set(info["faces"][2])):
        raise ValueError("shared corner")
    d, _ = balance.design(info)
    c = balance.loops(info, d)
    if not (d[1, 0] == 1 and d[2, 0] == -1 and np.all(abs(c).sum(0) == 5)):
        raise ValueError("orientation")
    e = np.eye(30)[0]
    u = e / 3
    predictions = []
    for _ in range(2, remote.WAIT + 1):
        v = c.T @ u
        triplet = 3 * np.sin(v / 3)
        doublet = -2 * np.sin(v / 2)
        e = e - 0.4 * c @ ((2 * triplet - 3 * doublet) / 5)
        outward = e[EDGES] * OUT
        predictions.append(np.r_[triplet[corners], doublet[corners], outward, outward])
        u += e / 3
    return np.array(predictions)


def local(t, corners):
    # No polarity, seed, appointments, contact words, detector outcomes,
    # remote channels or even the other half of the same loop trace.
    block = t["rate"][1 : remote.WAIT, corners]
    close = t["close"][1 : remote.WAIT, EDGES] * OUT
    mid = (
        (t["lo"][2 : remote.WAIT + 1, EDGES] + t["hi"][2 : remote.WAIT + 1, EDGES])
        * OUT
        / 2
    )
    return np.column_stack((block[:, :, 1], block[:, :, 3], close, mid))


def score(x, mu):
    amp = float(np.sum(x * mu) / 3)
    power = float(np.sum(mu * mu) / 3)
    return amp, float(np.logaddexp(amp, -amp) - log(2) - power / 2)


def verify(i, t, h, q, s):
    w = front._words(i)
    g = front._gains(front.field.layout(i), w, t["lab"])
    target = np.zeros_like(g[: remote.WAIT])
    target[0, 0] = s
    np.testing.assert_array_equal(g[: remote.WAIT], target)
    np.testing.assert_array_equal(h[1 : remote.WAIT], 0)
    if not steer.isolation(i) or i["ballots"] != a.RANK:
        raise ValueError("contact assumptions")
    k = remote.WAIT
    np.testing.assert_array_equal(w[k - 1, [4, 14], -1] // 3 % 3, [1 + q, 1 - q])
    choice = steer.observed(w[k, 14], t["lab"][k, 14], PEERS)
    order = np.argsort(q * t["close"][k - 1, EDGES] * OUT)
    np.testing.assert_array_equal(t["lab"][k, 14], np.array(PEERS)[order])
    fav = q * (t["lo"][k, EDGES] - t["hi"][k, EDGES]) * OUT > 0
    if choice != next((z for z in order if fav[z]), 3):
        raise ValueError("wrong release")
    return -q * int(DIRECTION[choice])


def report():
    rows = json.loads(remote.BOOK.read_bytes())["cases"]
    signs = np.random.default_rng([remote.SEED, 2]).choice([-1, 1], remote.N)
    presence = np.random.default_rng([remote.SEED, 3]).integers(2, size=remote.N)
    predictions = []
    scores = []
    effect = []
    errors = []
    mu = None
    for (expected, n, q, s), (name, (i, t, h)) in zip(
        remote.cases(), remote.load(), strict=True
    ):
        if name != expected:
            raise ValueError("arm ordering")
        if mu is None:
            mu = template(i)
            early = np.vstack((mu[1:], 0 * mu[0]))
            late = np.vstack((0 * mu[0], mu[:-1]))
        x = local(t, i["faces"][14])
        if s == -1:
            arms = {}
            choices = []
        arms[s] = x
        if s == signs[n]:
            estimate = score(x, mu)[0]
            observed = x * signs[n]
            scores.append(
                [
                    float(
                        (np.sum((observed - b) ** 2) - np.sum((observed - mu) ** 2)) / 6
                    )
                    for b in (0, -mu, early, late)
                ]
            )
        if s == presence[n] * signs[n]:
            present = score(x, mu)[1]
        # Verification is separate from the two local classifiers.
        if clock.commitment(i, t, h) != rows[name]["seals"][14]["active_sha256"]:
            raise ValueError("bad active record")
        choices.append(verify(i, t, h, q, s))
        if s == 1:
            for z in (-1, 1):
                errors.append(float(np.max(abs(arms[z] - arms[0] - z * mu))))
                np.testing.assert_allclose(arms[z][0], arms[0][0], atol=1e-10, rtol=0)
                if max(abs(arms[z][1] - arms[0][1])) < 0.01:
                    raise ValueError("missing third report")
            if min(np.diff(choices)) < 0:
                raise ValueError("opposite shift")
            effect.append(choices)
            predictions.append(
                [int(signs[n]), float(estimate), int(presence[n]), float(present)]
            )

    def results(hits):
        return dict(
            correct=int(hits), n=remote.N, tail=float(binom.sf(hits - 1, remote.N, 0.5))
        )

    sr = results(sum((z > 0) == (sign > 0) for sign, z, _, _ in predictions))
    pr = results(sum((lp > 0) == bool(active) for _, _, active, lp in predictions))
    power = float(np.sum(mu * mu) / 3)
    cut = float(np.arccosh(np.exp(power / 2)))
    sr["forecast"] = float(norm.cdf(sqrt(power)))
    pr["forecast"] = float(
        (
            2 * norm.cdf(cut / sqrt(power))
            - 1
            + norm.cdf((power - cut) / sqrt(power))
            + norm.cdf((-cut - power) / sqrt(power))
        )
        / 2
    )
    amplitude = float(mu[-1, 7])
    prob = steer.probability(amplitude)
    changes = np.diff(np.array(effect)[:, [0, -1]], axis=1).ravel()
    return dict(
        receipt=packet.digest(remote.BOOK),
        runs=len(rows),
        distinct=len({r["seals"][0]["active_sha256"] for r in rows.values()}),
        writes=sum(r["writes"] for r in rows.values()),
        seals=20 * len(rows),
        sign=sr,
        presence=pr,
        power=power,
        log_vs=dict(
            zip(
                ("zero", "reverse", "early", "late"),
                np.sum(scores, axis=0).tolist(),
                strict=True,
            )
        ),
        maximum_error=max(errors),
        last_outward=mu[-1, 6:9].tolist(),
        movement=dict(
            changes=int(sum(changes > 0)),
            by_q=[int(sum(changes[b::2] > 0)) for b in range(2)],
            mean=prob * remote.N,
            interval=binom.interval(0.99, remote.N, prob),
            signed_shift=float(np.mean(changes)),
        ),
        trials=predictions,
        directions=effect,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
