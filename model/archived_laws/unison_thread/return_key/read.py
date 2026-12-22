"""Sender-only guesses, hidden recipient measurements and a shared transfer audit."""

import json

import numpy as np
from scipy.special import logsumexp

from . import packet


def sender(launch, contact, win):
    """A only. Own outgoing and next shared words, plus A's own next offer winner."""
    if not np.isin(launch, [12, 68]).all():
        raise ValueError("outbound transfer")
    q = launch // 27 - 1
    shown = contact // 9 % 3 - 1 == q
    returned = contact // 3 % 3 - contact // 27 == q
    return 1 - 2 * shown, 1 - 2 * returned, q * win > 0


def remote(q, competing, opening, close, gain, trace, geometry, following):
    # The primary key uses no future record. Average signs, never raw angles.
    impulse = np.einsum(
        "ij,ikj->ik", (2 * trace[:, :, 0] - 3 * trace[:, :, 1]) / 5, geometry
    )

    def signs(residual):
        x = q[:, None] * residual
        if not np.isfinite(x).all() or (x == 0).any():
            raise ValueError("invalid comparison")
        return np.sign(x)[competing].reshape(-1, 2).astype(int)

    return signs(close - opening - gain - impulse), signs(close - following)


def predictions(data):
    t, a, b, q, ctl = data["rows"].astype(int).T
    w = data["words"]
    launchers = np.full(w[:-1].shape, -1, dtype="i2")
    launchers[np.isin(w[:-1], packet.ODD)] = data["moving"]

    def at(labels, target):
        match = labels == target[:, None]
        if not np.all(match.sum(1) == 1):
            raise ValueError("missing contact")
        return match.argmax(1)

    launch = w[t - 1, a, at(launchers[t - 1, a], b)].astype(int)
    contact = w[t, a, at(data["sender"], b)].astype(int)
    _, _, peers, orient, matrix = packet.chart()
    targets = peers[b]
    idx = np.arange(len(q))
    j = at(targets, a)
    win = np.sign((data["lo"] - data["hi"]) * orient[b]).astype(int)
    direct, material, favour = sender(launch, contact, -win[idx, j])
    np.testing.assert_array_equal(launch // 27 - 1, q)

    # Only the answer and audit use B's orders and meters.
    def ordered(labels, words):
        hit = targets[:, :, None] == labels[:, None, :]
        if not (hit.sum(2) == 1).all():
            raise ValueError("wrong local neighbours")
        return np.take_along_axis(words.astype(int), hit.argmax(2), 1)

    earlier = ordered(data["before"], w[t - 1, b])
    gain = earlier // 3 % 3 - earlier // 27
    nxt = ordered(data["after"], w[t, b])
    current, peer, after, other = [nxt // z % 3 for z in (27, 9, 3, 1)]
    np.testing.assert_array_equal(
        27 * peer[idx, j] + 9 * current[idx, j] + 3 * other[idx, j] + after[idx, j],
        contact,
    )
    np.testing.assert_array_equal(peer, 1)
    close = orient[b] * data["close"]
    ranks = np.argsort(-q[:, None] * close, axis=1)
    np.testing.assert_array_equal(np.take_along_axis(targets, ranks, 1), data["after"])
    if (np.diff(np.sort(close), axis=1) == 0).any():
        raise ValueError("priority tie")
    first = np.take_along_axis(q[:, None] * win < 0, ranks, 1)
    # The previous winner was the first opportunity to leave. No return
    # to B is possible through a sibling neighbour in these windows.
    live = (np.cumsum(first, axis=1) - first) == 0
    np.testing.assert_array_equal(
        np.take_along_axis(current - 1, ranks, 1), q[:, None] * live
    )
    np.testing.assert_array_equal(
        np.take_along_axis(after - 1, ranks, 1), q[:, None] * (live & ~first)
    )
    np.testing.assert_array_equal(material < 0, (direct < 0) & favour)
    hidden, late = remote(
        q,
        targets != a[:, None],
        orient[b] * data["opened"],
        close,
        gain,
        data["loop"],
        matrix[b],
        orient[b] * (data["lo"] + data["hi"]) / 2,
    )
    blank = np.sign(data["control"][:, 0] - data["control"][:, 1])
    if not np.all(abs(blank) == 1):
        raise ValueError("control tie")
    return dict(
        t=t,
        a=a,
        b=b,
        q=q,
        launch=launch,
        contact=contact,
        held=direct < 0,
        back=material < 0,
        favourable=favour,
        signs=hidden,
        key=hidden.mean(1),
        reference=late.mean(1),
        null=blank,
    )


def alignment(values):
    bets = np.array([0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8])
    joint = np.log1p(bets[:, None] * values).sum(1)
    return dict(
        n=len(values),
        correct=int((values > 0).sum()),
        wrong=int((values < 0).sum()),
        split=int((values == 0).sum()),
        log_e=float(logsumexp(joint) - np.log(len(joint))),
    )


def summarize(d):
    y = d["key"]
    f = d["favourable"]
    guess = 1 - 2 * d["held"]
    back = 1 - 2 * d["back"]
    return dict(
        presented=int(d["held"].sum()),
        returned=int(d["back"].sum()),
        presentation=alignment(y * guess),
        material=alignment((y * back)[f]),
        early=alignment(-y),
        zero_priority=alignment(guess * d["null"]),
        later=alignment(guess * d["reference"]),
    )


def report():
    parts = {}
    examples = {}
    for key, data in packet.load():
        p = predictions(data)
        parts[key] = p
        examples[key] = {k: v[0].tolist() for k, v in p.items()}
    joined = {k: np.concatenate([p[k] for p in parts.values()]) for k in p}

    def group(mask):
        return summarize({k: v[mask] for k, v in joined.items()})

    return dict(
        design=packet.PLAN,
        packets=packet.digest(packet.VIEW / "hashes.json"),
        all=summarize(joined),
        starts={k: summarize(p) for k, p in parts.items()},
        vacancy=group(joined["q"] < 0),
        double=group(joined["q"] > 0),
        home0=group(joined["a"] == 0),
        first=examples,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
