"""Follow each initially charged hand through the delivered slots and account for reset."""

import json
import numpy as np
from ..chime import sphere
from . import forecast, packet


def trace(origin, q, w, peers, hand):
    site = origin
    moves = 0
    like = False
    cancelled = None
    for t, row in enumerate(w):
        slot = 0
        while slot < 3:
            word = row[site, slot]
            a, b, x = word // 27, word // 9 % 3, word // 3 % 3
            peer = int(peers[t, site, slot])
            if cancelled is None:
                if a != 1 + q:
                    raise ValueError("lost deviation")
                if a == b:
                    like = True
                if abs(a - b) == 2:
                    cancelled = [t + 1, site, slot, peer]
            elif a != 1:
                raise ValueError("lost single")
            if (a + b) % 2 and a != x:
                if cancelled is None:
                    moves += 1
                site, slot = peer, peers[t, peer].tolist().index(site)
            slot += 1
        if hand[t, site]:
            if cancelled is None:
                raise ValueError("read on a live hand")
            return dict(
                origin=origin,
                q=q,
                moves=moves,
                like=like,
                cancelled=cancelled,
                release=t + 1,
                site=site,
                sign=int(hand[t, site]),
            )
    return dict(
        origin=origin, q=q, moves=moves, like=like, cancelled=cancelled, release=None
    )


def reset(w, hand):
    prior = np.zeros_like(hand, dtype=int)
    prior[1:] = hand[:-1]
    start = w // 27 - 1
    end = w // 3 % 3 - 1
    transfer = (prior[:, :, None] * (end**2 - start**2)).sum(2)
    if np.any(prior * start[:, :, 0]) or np.any(hand * end[:, :, -1]):
        raise ValueError("nonblank endpoint")
    np.testing.assert_array_equal(transfer, prior * end[:, :, -1] ** 2)
    return dict(
        removed=(transfer.sum(1) / 2).tolist(),
        positive=int((transfer > 0).sum()),
        negative=int((transfer < 0).sum()),
    )


def case(info, tape, hand):
    n = info["passes"]
    w = sphere._codes(info).reshape(20, n, 3).transpose(1, 0, 2).astype(int)
    first = info["initial_loads"]
    routes = [
        trace(i, a - 1, w, tape["lab"], hand) for i, a in enumerate(first) if a != 1
    ]
    for route in routes:
        t = route["release"]
        if t is None or not route["moves"] or route["like"] or t >= n:
            continue
        h = route["site"]
        q = w[t - 1, :, -1] // 3 % 3

        def predicted(sign):
            marks = hand[t - 1].copy()
            marks[h] = sign
            curves = forecast.coefficients(
                forecast.edges(info), q, marks, tape["close"][t - 1]
            )
            return forecast.predict(curves, q, "reply")[1:]

        ap, mp = predicted(1)
        am, mm = predicted(-1)
        route["changed_lists"] = np.flatnonzero((ap != am).any(1)).tolist()
        route["other_means"] = {
            str(i): float(mp[i] - mm[i]) for i in range(20) if i != h and mp[i] != mm[i]
        }
    return dict(routes=routes, reset=reset(w, hand))


def report():
    return {key: case(info, tape, hand) for key, info, tape, hand in packet.load()}


def choose(result):
    return sorted(
        (k, r["release"], r["site"], r["origin"])
        for k, entry in result.items()
        for r in entry["routes"]
        if r.get("other_means")
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
