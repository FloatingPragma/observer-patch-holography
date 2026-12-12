"""Full-contact release of a neutral shield with one red on the two inner sites."""

from collections import defaultdict
from itertools import product
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair import (
    release as r,
)

PATH = ((2, -1), (1, 1), (2, 2), (1, 4))
GREEN, UPPER = 3, 4
LOWER = (-4, 5)
COLOURS = ((-5, 4), (-4, -1), (-2, 4), (-1, 2), (-1, 8))


def neighbours(a):
    assert a[0] % 3 == a[1] % 3 != 0
    s = 1 if a[0] % 3 == 1 else -1
    return [(a[0] + s * i, a[1] + s * j) for i, j in ((1, 1), (1, -2), (-2, 1))]


def inventory():
    fixed = {}
    for a in (LOWER, *COLOURS):
        stock = r.LOWER if a == LOWER else GREEN
        fixed[a] = fixed[3 - a[0], 3 - a[1]] = stock
    assert len(fixed) == 12 and not set(fixed).intersection(PATH)
    occupied = (*PATH, *sorted(fixed))
    # A seam with upper singles at both ends annihilates every opening.
    sites = occupied + tuple(
        sorted({y for x in occupied for y in neighbours(x)} - set(occupied))
    )
    edges = sorted(
        {
            tuple(sorted((i, sites.index(y))))
            for i, x in enumerate(occupied)
            for y in neighbours(x)
        }
    )
    return sites, edges, tuple(fixed.get(x, UPPER) for x in sites[4:])


def axial(site):
    return (site[0] + 2 * site[1]) / 6


def paths(word, edges):
    """H applied once. Index by the terminal word and all electric increments."""
    output = defaultdict(float)
    zero = (0,) * len(edges)
    for e, (x, y) in enumerate(edges):
        if word[x] == word[y]:
            continue
        out = list(word)
        result = swap_term(word[x], word[y])
        out[x], out[y] = result.left, result.right
        delta = list(zero)
        delta[e] = result.flux
        output[word, zero] += 0.5
        output[tuple(out), tuple(delta)] -= 0.5
    return output


def resolve(blue):
    if blue not in (-1, 1):
        raise ValueError("Choose one signed blue opening")
    sites, edges, extra = inventory()
    psi = {
        word + extra: amplitude / 2
        for word, amplitude in zip(r.WORDS, r.packet(0, blue), strict=True)
        if amplitude
    }
    assert len(psi) == 4 and sum(x * x for x in psi.values()) == 1
    assert all(sum(CHARGE_THIRDS[s] for s in w) == 0 for w in psi)

    def pos(w):
        return axial(sites[w.index(r.RED)])

    landings = defaultdict(list)
    work = defaultdict(float)
    for w, a in psi.items():
        for (target, k), weight in paths(w, edges).items():
            landings[target].append((pos(w), k, a * weight))
            if target in psi:
                work[pos(w) - pos(target), k] += a * psi[target] * weight
    # <H psi | (2Y) | H psi> minus <H Y psi | H psi> and its adjoint.
    # Sum only paths to the same terminal word. Distinct writes are retained.
    response = defaultdict(float)
    for target, traces in landings.items():
        for (x, k, a), (y, lft, b) in product(traces, repeat=2):
            delta = tuple(s - t for s, t in zip(k, lft, strict=True))
            response[delta] += a * b * (2 * pos(target) - x - y)
    return edges, work, dict(response)


def calibrate(blue):
    """Full odd-work bins for axial kicks 0,π,−π,2π and real visibility slopes."""
    F = json.loads((r.HERE / "readings.json").read_text())["fine"]["gap"]
    edges, work, response = resolve(blue)
    zero = (0,) * len(edges)
    assert response.pop(zero) == 0
    weights = []
    allowed = set()
    for seam in [(0, 1), (2, 3)]:
        f = list(zero)
        f[edges.index(seam)] = 4
        plus, minus = tuple(f), tuple(-x for x in f)
        assert response[plus] == response[minus]
        weights.append(response.pop(plus) + response.pop(minus))
        allowed.update([plus, minus])
    assert not any(response.values())
    assert all(k == zero or k in allowed for _, k in work)
    assert all(abs(dx) in (0, 0.5) and (dx == 0 or k == zero) for dx, k in work)
    bins = [
        float(
            sum(
                a * (F if any(k) else 1) * np.cos(q * dx) for (dx, k), a in work.items()
            )
        )
        for q in (0, np.pi, -np.pi, 2 * np.pi)
    ]
    assert bins[1] == bins[2]
    return dict(bins=bins, mobility=(bins[3] - bins[0]) / 8, weights=weights)


if __name__ == "__main__":
    print(json.dumps([calibrate(blue) for blue in (-1, 1)], indent=2))
