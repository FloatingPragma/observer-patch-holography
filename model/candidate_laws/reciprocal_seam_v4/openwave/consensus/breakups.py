"""Isolated neutral fragments attaining each matching's absolute price floor."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
from math import pi

from ...research.free_records.box import cli
from ...research.tie_code.study import Q as charge, signed
from ..local_energy import binding
from .gap import START


def sign(x):
    a, b, c = x
    return (b - a) * (c - a) * (c - b) // 2


def exchange(w, j):
    return w[:j] + (w[j + 1], w[j]) + w[j + 2 :]


def squares(w):
    total = f = 0
    for label in w:
        f += charge[label]
        total += f * f
    assert f == 0
    return total


def signs(bank, active):
    norm = sum(v * v for v in bank.values())
    return [
        Q(sum(v * bank.get(exchange(w, j), 0) for w, v in bank.items()), norm)
        for j in active
    ]


def launch(p, active):
    bank = {w + (4 + p,): a for w, a in signed(p).items()}
    norm = sum(v * v for v in bank.values())
    assert norm == 7776
    groups = defaultdict(dict)
    for w, v in bank.items():
        groups[tuple(charge[i] for i in w)][tuple(i for i in w if i <= 3)] = v
    assert len(groups) == 81
    for b in groups.values():
        overlap = sum(sign(w[:3]) * sign(w[3:]) * v for w, v in b.items())
        assert 3 * overlap**2 == 36 * sum(v * v for v in b.values())
    sq = Q(sum(v * v * squares(w) for w, v in bank.items()), norm)
    s = signs(bank, active)
    assert active == [1, 3, 6, 8] and s[:3] == [-1] * 3
    return dict(
        charge_patterns=len(groups),
        squared_field=str(sq),
        signs=list(map(str, s)),
        mean_generator=float(sq / 108 + pi / 4 * sum(1 - x for x in s)),
    )


def windows(layer, n):
    # An interval either encounters only its middle L/C exchange or is idle.
    live = set(layer)
    for i in range(1, n - 5):
        for k in (1, 2):
            local = [j - i for j in range(i - 1, i + 5) if j in live]
            if local == [k] or not local:
                yield i, k, bool(local)


def daughter(k):
    bank = {}
    for x in permutations((1, 2, 3)):
        w = (x[0], 5, x[1], x[2])
        w = (4,) + w if k == 2 else w + (4,)
        for t in (w, exchange(w, k)):
            assert squares(t) == 6
            bank[(0,) + t + (0,)] = sign(x)
    assert len(bank) == 12 and signs(bank, [k + 1]) == [1]
    return bank


def daughter_case(data, t):
    sites, layers = data["sites"], data["layers"]
    options = list(windows(layers[t], len(sites)))
    live = [w for w in options if w[2]]
    a = live[0]
    b = live[-1] if live[-1][0] - a[0] > 20 else options[-1]
    gap = b[0] - a[0] - 5
    assert gap > 350
    rows = []
    debt = Q()
    for i, k, enabled in (a, b):
        bank = daughter(k)
        targets = sorted(
            j - i + 1 for j in layers[(t + 1) % len(layers)] if i - 1 <= j < i + 5
        )
        new = signs(bank, targets)
        debt += sum(1 - x for x in new)
        rows.append(
            dict(
                start=i,
                owners=sites[i : i + 5],
                orientation=k,
                active=enabled,
                next_bonds=[j + i - 1 for j in targets],
                next_signs=list(map(str, new)),
            )
        )
    return dict(
        matching=t + 1,
        empty_sites=gap,
        fragments=rows,
        next_switch_in_g=str(debt),
        preparation_fraction=str(Q(1, 12)),
    )


def intact():
    results = []
    for p in range(2):
        triples = [2, -1, -1] if not p else [-1, 2, 2]
        values = sorted(
            {
                sum(
                    q
                    for q, b in zip(triples + [charge[4 + p]], selection, strict=True)
                    if b
                )
                for selection in product((0, 1), repeat=4)
                if 0 < sum(selection[:3]) < 3
            }
        )
        assert 0 not in values
        results.append(values)
    return results


def read(mounted=False):
    data = binding.apparatus(mounted)
    layers = data["layers"]
    active = sorted(j - START for j in layers[0] if START - 1 <= j <= START + 9)
    assert sorted(j for layer in layers for j in layer) == list(
        range(len(data["sites"]) - 1)
    )
    return dict(
        release=data["release"],
        manifest=data["manifest_sha256"],
        launch_owners=data["sites"][START : START + 10],
        first_bonds=active,
        sources={name: launch(p, active) for p, name in enumerate(("N", "P"))},
        intact_N_P=intact(),
        floor_generator="1/9",
        floor_work="2/3",
        separated=[daughter_case(data, i) for i in range(len(layers))],
    )


if __name__ == "__main__":
    cli(read, __file__)
