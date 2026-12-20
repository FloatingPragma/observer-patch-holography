"""Test the early calibration on the late opportunities using only delivered channels."""

import json
import numpy as np
from ...unison_reply import packet, front
from . import runs, wait_runs, delay, read


def report():
    d, c = read.radar.calibration()
    arms = {}
    count = 0
    for case, (key, (i, t, h)) in zip(wait_runs.cases(), wait_runs.load(), strict=True):
        name, _, q, s, g, mode, *_ = case
        if name != key or g != 257 or h[g - 1, 11] == 0:
            raise ValueError("missing response")
        f = front._gains(front.field.layout(i), front._words(i), t["lab"])
        contrast = t["close"][g - 2, 9] - t["close"][g - 2, 10]
        want = np.zeros_like(f[: g + 3])
        want[0] = q * runs.W
        want[0, 0] = s
        edge = 9 if mode == "A" or (mode == "both" and s == -1) else 10
        want[g - 1, edge] = -1
        np.testing.assert_array_equal(f[: g + 3], want)
        if mode == "both":
            np.testing.assert_allclose(
                contrast, -s * 0.18934662442788683 - 0.001, atol=1e-8, rtol=0
            )
        arms[q, s, mode] = t
        count += len(h)
    np.testing.assert_array_equal(d[11, [9, 10]], [1, 1])
    out = []
    for q in runs.POL:
        p, m = [arms[q, s, "both"] for s in (1, -1)]
        delta = (p["close"][:256] - m["close"][:256])[:, [9, 10]]
        first = int(np.flatnonzero(abs(delta[:, 0] - delta[:, 1]) > 1e-8)[0]) + 1
        if first != 4:
            raise ValueError("outward")
        for s in (-1, 1):
            a, b, w = [arms[q, s, mode] for mode in ("A", "B", "both")]
            z = a["close"][:260, 0] - b["close"][:260, 0]
            on = int(np.flatnonzero(abs(z) > 1e-8)[0]) + 1
            if on != 260:
                raise ValueError("late arrival")
            np.testing.assert_allclose(
                z[-1], -0.0139652867 if s < 0 else -0.0139077569, atol=1e-8, rtol=0
            )
            for mode, t in zip(("A", "B", "both"), (a, b, w), strict=True):
                neutral = arms[0, s, mode]
                np.testing.assert_allclose(
                    t["rate"][:260], neutral["rate"][:260], atol=1e-8, rtol=0
                )
                np.testing.assert_allclose(
                    t["close"][:260] - neutral["close"][:260],
                    np.broadcast_to(q * runs.W, (260, 30)),
                    atol=1e-8,
                    rtol=0,
                )
            np.testing.assert_allclose(
                w["close"][:260, 0],
                (a if s < 0 else b)["close"][:260, 0],
                atol=1e-8,
                rtol=0,
            )
            out.append(
                dict(
                    q=q,
                    s=s,
                    first=first,
                    contrast=float(w["close"][255, 9] - w["close"][255, 10]),
                    exit=9 if s < 0 else 10,
                    reply=on,
                    change=float(z[-1]),
                    prior=float(abs(z[:-1]).max()),
                )
            )
    u = max(
        delay.fit(c, arms[q, 1, "both"]["rate"][:4] - arms[q, -1, "both"]["rate"][:4])[
            "speed"
        ]
        for q in runs.POL
    )
    return dict(
        receipt=packet.digest(wait_runs.BOOK),
        arms=len(arms),
        writes=count,
        seals=len(arms) * 20,
        traces=out,
        ratios=[delay.limit(w, a, a, 257) for w in (u, 0.4) for a in (0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
