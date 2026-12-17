"""Compare the same signed two-port impulse instrument across four held material records."""

import json

import sympy as sy

from .rail_extension import (
    HERE,
    Cut,
    collect,
    decode,
    digest,
    prior,
    qa,
    qr,
    read,
    region,
)

BOOK = {"Q": 11, "BK": 7}


def make():
    cap, lags = prior()
    data = read("rail_extension")
    lags.extend(decode(data["returns"][str(i)]["table"]) for i in (10, 11))
    g, edges, _ = region(cap, {i: r for i, *r in data["registration"]})
    c = Cut()
    _, h, p, ids = qr.apparatus()
    trits = {}
    checked = 0
    for name, j in zip(qr.NAMES, ids, strict=True):
        start = qr.sharp(h, p, j, False)
        row = {}
        for tag, i in BOOK.items():
            a, b = [collect(c, g, start, t, edges[i], 11) for t in (-1, 1)]
            row[tag] = str((a[1][0][edges[i]] + b[1][0][edges[i]]) / 2)
            for n in range(1, 12):
                for t, d in enumerate(edges):
                    assert (a[n][0][d] - b[n][0][d]) / (2 * qa.PHASE) == lags[n][i, t]
                    checked += 1
        trits[name] = row
    XY = {}
    for key, r in trits.items():
        XY[key] = [
            str(9 * sy.Rational(r["Q"]) / 2),
            str((9 * sy.Rational(r["BK"]) + 13) / 4),
        ]
    assert len(set(map(tuple, XY.values()))) == 4
    return {
        "scope": "2a to 2b. Simulated follow-up on four sharp closures, DE background. Compare the odd pulse response and the even mean at fixed registration. No exposure or area readout supplied.",
        "source": cap["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_extension.json",
                "rail_caps.json",
                "rail_layers.json",
                "rail_ninth.json",
            )
        },
        "launch_rows": BOOK,
        "identical_odd_responses_checked": checked,
        "first_even_means": trits,
        "calibrated": XY,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
