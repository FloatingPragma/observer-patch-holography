"""Recover the exchange mean from ordinary seat questions and booked whole swaps."""

import json
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from . import third_crossing as tc

OUT = Path(__file__).with_suffix(".json")
EPS = 1e-7


def apparatus(arm, f, shift=0.0, fee=0.0, mirror=False):
    """Six placement sector, same balanced exterior throughout each trial."""
    homes = arm["holders"]
    links = [tuple(homes[k : k + 2]) for k in np.argsort(arm["ranks"])]
    s = tc.dynamics.Sector(
        links, dict(zip(homes, (5, 5, 0, 0), strict=True)), [f, 0, 0]
    )
    assert links[0] == tuple(homes[1:3]) and s.layers == ((0,), (1, 2))
    ids = [s.owners.index(h) for h in homes]
    names = [tuple(i for i, j in enumerate(ids) if w[j]) for w in s.words]

    def step(k):
        layer = s.layers[k]
        h = s._generator(layer)
        h[names.index((2, 3)), names.index((2, 3))] += shift
        if k == 1:
            unmatched = (s.swaps[list(layer)] != np.arange(len(names))).sum(axis=0)
            h += np.diag(fee * unmatched)
        if mirror:
            # -J H J with J=(-1)^(sum of occupied seat indices).
            h -= 2 * np.diag(np.diag(h))
        return expm(-1j * h)

    return (
        names,
        s.launch(),
        step(0),
        step(1),
        s.swaps[0],
        s.swaps[links.index(tuple(homes[:2]))],
    )


def block(at, names):
    pair = {1: ((0, 1), (0, 2)), 3: ((1, 3), (2, 3))}[at]
    return [names.index(tag) for tag in pair]


def route(ap, at, tag, pre, post, entry=None):
    """Joint rates for a successful outer-seat check and the final left/right seat."""
    names, v, c, o, swap, outer = ap
    ids = block(at, names)
    x = np.zeros_like(v)
    if entry is None:
        v = c @ v
        if at == 3:
            v = c @ (o @ v)
        x[ids] = v[ids]
    else:
        x[ids] = entry
    before = abs(x[ids]) ** 2
    y = o @ (x[swap] if pre else x)
    if tag:
        y = y[outer]
    final = c @ (y[swap] if post else y)
    return before, abs(final[ids]) ** 2


def longer(ap):
    """After C, check the stop-1 flag, then O S C O with no outer booking."""
    names, v, c, o, swap, _ = ap
    flagged = np.zeros_like(v)
    ids = block(1, names)
    flagged[ids] = (c @ v)[ids]
    mid = c @ (o @ flagged)[swap]
    occupied = [i for i, z in enumerate(names) if 2 in z]
    return float(sum(abs((o @ mid)[occupied]) ** 2))


def records(ap, at):
    rows = []
    for tag in (False, True):
        start, t0 = route(ap, at, tag, False, False)
        _, t1 = route(ap, at, tag, True, True)
        _, tm = route(ap, at, tag, False, True)
        rows.append(
            dict(
                kept=float(t0.sum() + t1.sum()),
                right=float(t0[1]),
                paired=float(t1[1]),
                mixed=float(tm[0]),
            )
        )
    return dict(flag=float(start.sum()), moved=float(start[1]), rows=rows)


def _sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ValueError("Unresolved orientation")


def decode(at, data, eps=EPS):
    """Assume equal signs of the two local hop-versus-stay imaginary parts."""
    f = arb(data["flag"], eps)
    p = arb(data["moved"], eps) / f
    t = p * (1 - p)
    tables = []
    for row in data["rows"]:
        h = arb(row["kept"], 2 * eps) / f
        z = (arb(row["mixed"], eps) / (f * t) - h) / 2
        right = arb(row["right"], eps) / f
        paired = arb(row["paired"], eps) / f
        tables.append((h, z, right, paired))
    h0, z0, y0, y0s = tables[0]
    h1, z1, y1, y1s = tables[1]
    i0sq = h0 - 1 - z0 * z0
    # Stronger projection along the real axis after the extra outer swap.
    margin = z1 * z1 * (h0 - 1) - z0 * z0 * (h1 - 1)
    if not (t > 0 and i0sq > 0 and margin > 0):
        raise ValueError("Insufficient visibility")
    ksq = (t - (2 * t * h1 - y1 - y1s) / (4 * z1)) / 2
    if not ksq > 0:
        raise ValueError("Unresolved gain")
    outer_hop = (h1 - 1) / (h0 + h1 - 2)
    if not (p > 0.49 and outer_hop > 0.49):
        raise ValueError("Short rotation guard not certified")
    gain = (-1 if at == 1 else 1) * _sign(z1) * 4 * (ksq * i0sq).sqrt()
    j = (y0 - y0s) / (2 * gain)
    return dict(
        gain=gain,
        odd=f * (1 - 2 * j) / 2,
        signed=j / p,
        margin=margin,
        centre_hop=p,
        outer_hop=outer_hop,
    )


def odd_rate(at, cal, success, right):
    """Use calibrated gain on any input restricted to the same outer flag.

    right[i,j] is the joint right rate with pre-swap i, post-swap j, no tag.
    """
    model = decode(at, cal, 0.0)
    h = cal["rows"][0]["kept"] / cal["flag"]
    offset = (1 - 2 * float(model["centre_hop"])) * (h - 2) * (1 if at == 1 else -1)
    x = (sum(right[:, 0]) - sum(right[:, 1]) - success * offset) / float(model["gain"])
    return (success - x) / 2


def report():
    inp = json.loads(tc.eg.INPUT.read_bytes())
    prior = json.loads(tc.OUT.read_bytes())
    assert prior["manifest"] == inp["manifest"] == tc.eg.sg.PIN
    paths = []
    with ctx.workprec(120):
        for arm, table in zip(inp["arms"], prior["paths"], strict=True):
            assert arm["holders"] == table["holders"]
            groups = {}
            for kind in ("native", "screened", "outer_fee"):
                rows = []
                pairs = {}
                for old in table["rows"]:
                    f = old["f"]
                    ap = apparatus(
                        arm,
                        f,
                        shift=-f / 18 if kind == "screened" else 0,
                        fee=old["fee"] if kind == "outer_fee" else 0,
                    )
                    raw = [records(ap, at) for at in (1, 3)]
                    cols = [decode(at, r) for at, r in zip((1, 3), raw, strict=True)]
                    pairs[f] = [x["signed"] for x in cols]
                    rows.append(
                        dict(
                            f=f,
                            rates=raw,
                            estimates=[
                                {key: tc.eg.endpoints(x) for key, x in col.items()}
                                for col in cols
                            ],
                        )
                    )
                span = pairs[0][0] - pairs[-3][0]
                for row in rows:
                    a, b = pairs[row["f"]]
                    row["relative"] = tc.eg.endpoints((b - a) / span)
                groups[kind] = dict(rows=rows, chi_over_g=tc.eg.endpoints(span / 9))
            control = [
                dict(
                    f=f,
                    native=longer(apparatus(arm, f)),
                    reversed=longer(apparatus(arm, f, mirror=True)),
                )
                for f in pairs
            ]
            paths.append(dict(holders=arm["holders"], longer=control, **groups))
    return dict(manifest=inp["manifest"], tolerance=EPS, paths=paths)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
