"""Sensitivity of the final 16 to 7 work comparison to one specified later grant."""
from pathlib import Path
from runpy import run_path

W = run_path(str(Path(__file__).with_name("work.py")))
SIX = (7, 16, 33, 18, 35, 52)


def add_unit(near, base, u):
    # An earlier purchase and this later payment commute in final issue totals.
    stock, hand = base["stock"].copy(), base["hand"].copy()
    while u != len(near)-1 and stock[u]:
        v = near[u][hand[u]]
        hand[u] = (hand[u]+1) % 3
        u = v
    if u != len(near)-1:
        stock[u] = 1
    return dict(stock=stock, hand=hand)


def numerators(near, base):
    left, right = [W["tally"](near, base, u, 4095) for u in (16, 7)]
    return [x[16]-x[7]-y[16]+y[7] for x, y in zip(left, right, strict=True)]


def check():
    near = W["prepare"](202, seed=1477).near.tolist()
    base = W["archive"]()["terminal"]
    original = numerators(near, base)
    choices = [numerators(near, add_unit(near, base, u)) for u in SIX]
    assert (original[3], choices[0][3]) == (6, 8)
    swings = [max(row)-min(row) for row in zip(original, *choices, strict=True)]
    assert (sum(bool(d) for d in swings), max(swings), swings[-1]) == (4026, 6, 2)
    print("Bids with a change, largest numerator span and final span:",
          sum(bool(d) for d in swings), max(swings), swings[-1])
    return swings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
