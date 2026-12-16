"""When can the six ordered colours still be two independent triples?"""

from functools import cache
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import verify_packed_phase as prior

OUT = Path(__file__).with_suffix(".json")
Q = {"C": 1, "D": -3, "U": 0, ".": 0}


def footprints(positive, gates):
    """All possible terminal masks and their ordered positive-positive turns."""
    live = {tuple(positive): ()}
    for k in gates:
        after = {}
        for mask, turns in live.items():
            if mask[k] and mask[k + 1]:
                turns += (sum(mask[:k]),)
            assert mask not in after
            after[mask] = turns
            if mask[k] != mask[k + 1]:
                other = mask[:k] + mask[k : k + 2][::-1] + mask[k + 2 :]
                assert other not in after
                after[other] = turns
        live = after
    return live


def decoder(word, gates):
    result = {}
    occupied = set()
    sizes = []
    for j in range(4):
        start = "." * j + word + "." * (3 - j)
        masks = footprints([x != "." for x in start], gates)
        assert occupied.isdisjoint(masks)
        occupied.update(masks)
        sizes.append(len(masks))
        colours = footprints([x == "C" for x in start], gates)
        assert all(turns.count(2) <= 1 for turns in colours.values())
        for occ in masks:
            result[occ] = j, colours
    return result, sizes


def determinants():
    """Ten unnormalized determinant products and adjacent rank permutations."""
    words = sorted(set(permutations((0, 0, 1, 1, 2, 2))))

    def sign(w, inds):
        a, b, c = (w[i] for i in inds)
        return (b - a) * (c - a) * (c - b) // 2

    d = []
    for i, j in combinations(range(1, 6), 2):
        left = (0, i, j)
        right = sorted(set(range(6)) - set(left))
        d.append([sign(w, left) * sign(w, right) for w in words])
    swaps = [
        [words.index(w[:i] + w[i : i + 2][::-1] + w[i + 2 :]) for w in words]
        for i in range(5)
    ]
    return np.array(d, dtype=np.int64), swaps


def weights(d, swaps, turns):
    """Numerators and denominator of nine times the squared overlaps."""
    x, y = d, np.zeros_like(d)
    for i in turns:
        x, y = x - y[:, swaps[i]], y + x[:, swaps[i]]
    values = 9 * ((x @ d.T) ** 2 + (y @ d.T) ** 2)
    norm = 36**2 * 2 ** len(turns)
    return values, norm


def check_angles(histories):
    d, swaps = determinants()
    for length in range(4):
        for turns in combinations(range(5), length):
            if any(k + 1 in turns for k in turns):
                continue
            w, norm = weights(d, swaps, turns)
            assert np.max(w - np.diag(np.diag(w))) <= 5 * norm
            for i, row in enumerate(d):
                if any(not np.array_equal(row[swaps[k]], -row) for k in turns):
                    assert w[i, i] <= 5 * norm
    for turns in histories:
        w, norm = weights(d, swaps, turns)
        assert w[0].max() == w[0, 0] == (5 if 2 in turns else 9) * norm


def chances(word, entering, gates, table):
    """One pass. Final full stock words cannot receive two different paths."""
    bank = {"." * j + word + "." * (3 - j): arb(1) for j in range(4)}

    @cache
    def rates(e, f):
        a, b = prior.coefficients(e, f)
        return abs(a) ** 2, abs(b) ** 2

    for k in gates:
        out = {}
        for w, p in bank.items():
            x, y = w[k : k + 2]
            assert w not in out
            if x == y:
                out[w] = p
            else:
                e = entering + sum(Q[c] for c in w[: k + 1])
                stay, cross = rates(e, e + Q[y] - Q[x])
                other = w[:k] + y + x + w[k + 2 :]
                assert other not in out
                out[w], out[other] = p * stay, p * cross
        bank = out
    total = [arb(0) for _ in range(4)]
    hit = [arb(0) for _ in range(4)]
    for w, p in bank.items():
        j, paths = table[tuple(x != "." for x in w)]
        total[j] += p
        if 2 in paths[tuple(x == "C" for x in w)]:
            hit[j] += p
    assert all((p - 1).abs_upper() < arb("1e-28") for p in total)
    return [prior.centre(x) for x in hit]


def receipt():
    spec = prior.inputs()
    gates = sum(spec["guide"]["layers"], [])
    table, sizes = decoder(spec["words"]["N"], gates)
    paths = {t for _, values in table.values() for t in values.values()}
    check_angles(paths)
    with ctx.workprec(144):
        rates = {
            side: chances(body, spec["entering"][side], gates, table)
            for side, body in spec["words"].items()
        }
    return dict(
        guide=spec["guide"],
        visits=4,
        footprints=sizes,
        crossed_histories=sum(2 in p for p in paths),
        scale=prior.UNIT,
        crossing=rates,
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
