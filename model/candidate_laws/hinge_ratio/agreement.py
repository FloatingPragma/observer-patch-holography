"""An overlapping finite question on the first received packets."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from .kernel import release


def tree_sides(screen, root, rank):
    parent, _ = law.tree(screen, root, rank)
    for i, k in zip(*screen.sides(), strict=True):
        a, b = screen.homes[i, k], screen.homes[i, (k + 1) % 3]
        if parent[a] == b or parent[b] == a:
            yield int(i), int(k)


def switched(s, opening, selected):
    flip = np.ones(s.n_homes, dtype=int)
    flip[list(selected)] = -1
    return opening * flip[:, None] * flip[s.across]


def report(x, k):
    """Common contact first, then the two other incoming signs and the edit bit."""
    words = np.roll(x, (-k, -k), axis=(0, 1))
    signs = np.sign(words[0])
    if not signs.all() or np.any(signs != np.sign(words)):
        raise ValueError("Missing or mixed sign")
    a, b, c = abs(words[:, 0])
    bit = (a + b - c - 2) / 2
    if bit not in (0, 1):
        raise ValueError("Inconsistent reversal")
    return (*map(int, signs), int(bit))


def orbit():
    s = Screen(0)
    seed = 14130311
    base = law.opening(s, seed)
    i, k = next(tree_sides(s, 0, None))
    j, l = int(s.across[i, k]), int(s.back[i, k])
    group = sorted(({i, j} | set(s.across[i]) | set(s.across[j])) - {i})
    if len(group) != 5:
        raise ValueError("The two receiving stars do not form a tree")
    rows = []
    traces = sha256()
    for bits in product(range(2), repeat=6):
        opening = switched(
            s, base, [h for h, b in zip(group, bits[:5], strict=True) if b]
        )
        if bits[-1]:
            opening[i, k] *= -1
            opening[j, l] *= -1
        data, sha = release(s, opening, 1)
        traces.update(bytes.fromhex(sha))
        a, b = report(data[0, i], k), report(data[0, j], l)
        if a[0] != -b[0] or a[3] != b[3]:
            raise ValueError("Shared report disagrees")
        rows.append((a, b))
    if len(set(rows)) != 64:
        raise ValueError("Missing or repeated comparison")
    rival = [pair for pair in rows if pair[0][1] == pair[1][1]]
    for side in range(2):
        if Counter(z[side] for z in rows) != Counter(z[side] for z in rival * 2):
            raise ValueError("Marginals changed")
    # Condition an independent reference with twice the weight on one private sign.
    weights = [2 if a[1] > 0 else 1 for a, _ in rows]
    return dict(
        level=0,
        root=0,
        seed=seed,
        contact=[[i, k], [j, l]],
        sha256=traces.hexdigest(),
        outcomes=len(rows),
        rival=len(rival),
        uniform_positive=sum(a[1] > 0 for a, b in rows),
        bias_positive=sum(
            w for w, (a, b) in zip(weights, rows, strict=True) if a[1] > 0
        ),
        bias_total=sum(weights),
    )


if __name__ == "__main__":
    print(json.dumps(orbit(), indent=2))
