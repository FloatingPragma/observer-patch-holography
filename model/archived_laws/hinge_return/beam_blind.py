"""Source and opposite-receiver ambiguity under one unknown extra reversal."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json
import sys

import numpy as np

from ..hinge import law
from ..hinge.packet_clock.field import unfold
from ..hinge.three_regions import rotation
from .beam import Bench, D, PATH, SEED, STOP, lane, survey

MASKS = tuple(combinations(range(6), 3))
OUTSIDE = (192, 256)


def placements(bench):
    """Eligible tree edges meeting the response region, plus one distant control."""
    s = bench.s
    home, _ = rotation(s)
    parent, _ = law.tree(s)
    kids = np.flatnonzero(parent >= 0)
    h, k = s.slot(kids, parent[kids])
    tree = {tuple(sorted((int(i), int(j)))) for i, j in zip(h, s.across[h, k])}
    rays = set(np.ravel(bench.rays))
    allowed = []
    allowed_outside = False
    for a, b in sorted(tree):
        orbit = {(a, b), (home[a], home[b]), (home[home[a]], home[home[b]])}
        ends = {h for e in orbit for h in e}
        if len(ends) != 6 or rays & ends:
            continue
        if not all(tuple(sorted(e)) in tree for e in orbit):
            continue
        if {a, b} & bench.region:
            assert (ends & bench.region) <= {a, b}
            allowed.append((a, b))
        elif (a, b) == OUTSIDE:
            allowed_outside = not ends & bench.region
    assert len(allowed) == 32 and allowed_outside
    return allowed + [OUTSIDE]


def propagate(bench, configs, reverse, control):
    """Calculate all signatures on the regular chart, in integers scaled by 6**STOP."""
    s = bench.s
    route = PATH[::-1] if reverse else PATH
    patch = unfold(s, PATH[6], 9)
    index = {h: i for i, h in enumerate(sorted(bench.region))}
    n = len(index)
    take = np.full((n, 3), 3 * n, dtype=int)
    signs = np.zeros((n, 3), dtype=np.int64)
    for h, i in index.items():
        x, _, side, turn, _ = patch[h]
        for k, j in enumerate(s.across[h]):
            if j in index:
                take[index[j], s.back[h, k]] = 3 * i + k
                signs[i, k] = (-1) ** (side + (x % 2) * int((turn + k) % 3 == 2))
    q = np.full((len(configs), n), 3, dtype=np.int64)
    if not control:
        for i, (edge, mask) in enumerate(configs):
            for bit in mask:
                for h in PATH[1 + 2 * bit : 3 + 2 * bit]:
                    q[i, index[h]] = 4
            for h in edge:
                if h in index:
                    q[i, index[h]] = 4
    x = np.zeros((*q.shape, 3), dtype=np.int64)
    x[:, index[route[0]], :] = 1
    direct = lane(s, route[-1], route[-2])
    s_prev = u_prev = 0
    out = []
    # Eliminate the stored word. Use only the previous sum and common output.
    # The truncated patch is contractive. Each input is at most sqrt(3)*6**t.
    assert 100 * 6**STOP < 2**63
    for t in range(1, STOP + 1):
        total = x.sum(axis=2)
        u = (12 // q) * (total + 6 * s_prev) + (6 - 36 // q) * u_prev
        s_prev, u_prev = total, u
        ports = (u[:, :, None] - 6 * x) * signs
        x = np.pad(ports.reshape(len(q), -1), ((0, 0), (0, 1)))[:, take]
        y = x[:, index[route[-1]], :]
        if t < D:
            assert not y.any()
        else:
            out.append(np.roll(y, -direct, axis=1) * 6 ** (STOP - t))
    z = np.stack(out, axis=1)
    prompt = z[:, 0, 0]
    assert np.all(prompt == prompt[0]) and prompt[0]
    return z * int(np.sign(prompt[0])), abs(int(prompt[0]))


def catalogue(bench, control):
    configs = list(product(placements(bench), MASKS))
    a, scale = propagate(bench, configs, False, control)
    b, other = propagate(bench, configs, True, control)
    assert scale == other and np.array_equal(a.sum(axis=2), b.sum(axis=2))
    return configs, np.stack([a, b], axis=1), scale


def lookup(keys, opposite, masks):
    classes = defaultdict(set)
    outcomes = defaultdict(set)
    for key, other, m in zip(keys, opposite, masks, strict=True):
        classes[tuple(key)].add(m)
        outcomes[tuple(key)].add(tuple(other.ravel()))
    return dict(classes), dict(outcomes)


def distinguish(configs, words, scale):
    masks = [m for _, m in configs]
    ids = np.array([MASKS.index(m) for m in masks])
    rows = {}
    for arm in (0, 1):
        for summed in (True, False):
            if summed and arm:
                continue
            data = words[:, arm]
            if summed:
                data = data.sum(axis=2)
            tag = "sum" if summed else ("forward", "reverse")[arm]
            rows[tag] = []
            for end in range(15, STOP + 1):
                keys = data[:, : end - D + 1].reshape(len(ids), -1)
                sources, other = lookup(keys, words[:, 1 - arm], masks)
                unique = sum(len(sources[tuple(x)]) == 1 for x in keys)
                predict = sum(len(other[tuple(x)]) == 1 for x in keys)
                rows[tag].append(
                    [len(sources), unique, predict, max(map(len, sources.values()))]
                )
            hamming = keys.shape[1]
            gap = None
            for i, key in enumerate(keys):
                diff = np.abs(keys[ids != ids[i]] - key)
                hamming = min(hamming, int(np.count_nonzero(diff, axis=1).min()))
                delta = int(diff.max(axis=1).min())
                gap = delta if gap is None else min(gap, delta)
            rows[tag].append([hamming, str(Q(gap, scale))])
    return rows


def collect(control=False):
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    bench = Bench()
    configs, words, scale = catalogue(bench, control)
    result = distinguish(configs, words, scale)
    readers = [
        lookup(
            words[:, a].reshape(len(words), -1),
            words[:, 1 - a],
            [m for _, m in configs],
        )
        for a in range(2)
    ]
    scores = [dict(unique=0, forecast=0, missing=0) for _ in readers]
    records = {}
    for i, edge in enumerate(placements(bench)):
        mask = MASKS[i % len(MASKS)]
        observed, raw = survey(Bench(extra=edge), control, SEED + 5, choices=[mask])
        records["-".join(map(str, edge))] = raw
        ((actual, response),) = observed.items()
        data = response * scale
        for arm, (sources, other) in enumerate(readers):
            key = tuple(data[arm].ravel())
            scores[arm]["unique"] += int(sources.get(key) == {actual})
            scores[arm]["forecast"] += int(
                other.get(key) == {tuple(data[1 - arm].ravel())}
            )
            scores[arm]["missing"] += int(key not in sources)
        assert np.array_equal(data, words[configs.index((edge, actual))])
    return dict(
        law="hinge" if control else "hinge_return",
        analysis=result,
        scores=scores,
        records=records,
    )


if __name__ == "__main__":
    print(json.dumps(collect("--hinge" in sys.argv), indent=2))
