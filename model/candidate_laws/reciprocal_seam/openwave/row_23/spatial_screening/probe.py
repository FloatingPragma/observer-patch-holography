"""Check an additional colour's integer bond work on all spatial meter routes."""

import argparse
from fractions import Fraction as F
import json
from itertools import pairwise

from .measure import ARMS, EXITS, HERE, RING, UNIT, c, excursion, gates


def meter(labels, field, r, i):
    """Only the lower address r and the chosen bond i control the procedure."""
    stocks, flux = labels.copy(), field.copy()
    assert stocks[RING[r]] == 5
    u, v = RING[i], RING[(i + 1) % 10]
    link, sign = c.work.oriented((u, v))
    steps = []
    if r == i:
        steps.append([u, RING[i - 1]])
    elif r == (i + 1) % 10:
        steps.append([v, RING[(i + 2) % 10]])
    path = c.B + RING[1 : i + 1]
    steps.extend([path, path[-2::-1]])
    for p in steps:
        assert all(c.work.oriented(e)[0] != link for e in pairwise(p))
        c.work.shift(stocks, flux, p)
    assert stocks[u] == 1 and stocks[v] == 0 and flux[link] == field[link]
    base = c.work.energy(flux)
    c.work.shift(stocks, flux, [u, v])
    cost = 18 * (c.work.energy(flux) - base)
    assert stocks[u] == 0 and stocks[v] == 1
    assert flux[link] - field[link] == -sign
    c.work.shift(stocks, flux, [v, u])
    for p in reversed(steps):
        c.work.shift(stocks, flux, p[::-1])
    assert stocks == labels and flux == field
    assert cost == 1 - 2 * sign * field[link]
    return int(cost)


def readings(rows):
    labels, field, _ = c.work.assemble(c.rim.load_chart(), 0, "colour")
    for j, owner in EXITS.items():
        assert owner not in labels
        labels[owner] = 0
        field[c.work.oriented((RING[j], owner))[0]] = F()
    prices = {}
    for r in range(10):
        for j in [0, *ARMS]:
            ls, fs = labels.copy(), field.copy()
            if j:
                excursion(ls, fs, j)
            assert ls[c.B[0]] == 1
            prices[r, j] = [meter(ls, fs, r, i) for i in range(10)]
        c.work.shift(labels, field, [RING[r], RING[(r + 1) % 10]])
    # A turn adds a common offset. No path, stock exchange or seam increment
    # in the procedure depends on that offset.
    assert [(b, n) for b, n, *_ in rows] == [
        (b, n) for b in (-1, 0, 1) for n in range(-32, 33)
    ]
    for b, n, word, _ in rows:
        turns, r = divmod(n, 10)
        for j in [0, *ARMS]:
            assert [x - 2 * (3 * turns - b) for x in prices[r, j]] == [
                1 - 2 * (e - int(i < j)) for i, e in enumerate(word)
            ]
    return [[r, j, *p] for (r, j), p in prices.items()]


def comparison():
    source = HERE / "records.json"
    data = json.loads(source.read_bytes())
    assert all(data[k] == v for k, v in c.inputs().items())
    assert data["extra_gates_sha256"] == gates(None, False)
    assert data["arms"] == ARMS and data["scale"] == UNIT
    prices = readings(data["bias_n_word_relative_prices_x18"])
    trials = []
    for h in data["histories"]:
        d = h["denominator"]
        blank = [UNIT - 2 * z for z in h["zero_drive"]]
        contrasts = []
        for j, parked, on in zip(ARMS, h["frozen"], h["with_write"], strict=True):
            for i, e in enumerate(parked):
                assert abs(d * (UNIT - 2 * e - blank[i]) - 2 * UNIT * (i < j)) <= 2 * d
            contrasts.append(
                [d * (UNIT - 2 * e - blank[i]) // 2 for i, e in enumerate(on)]
            )
        # Record all ten prices on one held incident route, in raw work units
        # scaled by 18*UNIT. Check the frozen comparison on every route above.
        k = ARMS.index(6)
        trials.append(
            [
                h["bias"],
                h["cut"],
                h["step"],
                d,
                blank,
                [UNIT - 2 * e for e in h["with_write"][k]],
                contrasts[k],
            ]
        )
    assert len(trials) == 24
    return dict(
        records_sha256=c.digest(source),
        manifest_sha256=data["manifest_sha256"],
        probe_access=c.B,
        address_prefix_ten_exact_prices_x18=prices,
        scale=UNIT,
        held6_bias_cut_step_d_blank_and_on_x18scale_gain_xscale=trials,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    observed = comparison()
    target = HERE / "probe.json"
    if parser.parse_args().write:
        with target.open("x") as out:
            json.dump(observed, out, separators=(",", ":"))
            out.write("\n")
    assert json.loads(target.read_bytes()) == observed
    print("900 reversible meter reads, 17,550 price identities, 24 held comparisons.")
