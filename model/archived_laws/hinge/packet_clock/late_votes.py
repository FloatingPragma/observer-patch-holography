"""Report four Hinge counts using only low bits, at separate local cuts."""

from hashlib import sha256
import json
import numpy as np
from .. import law
from ..screen import Screen
from .syndrome import dictionary, edges, flip, paths, release


def pack(own, neighbours):
    return own + neighbours @ np.array([3, 9, 27])


def reports(own, incoming):
    """Only two bits of one word, four bits of the next triple per receiver."""
    home = (own - 3) % 4
    low = incoming % 16
    absolute = np.minimum(low, 16 - low)
    if np.any(home == 3) or not np.isin(absolute, [1, 4, 7]).all():
        raise ValueError("Invalid local residue")
    return pack(home, (7 - absolute) // 3)


def closest(table, heard, missing):
    keep = np.ones(len(heard), dtype=bool)
    keep[missing] = False
    errors = np.count_nonzero(table[:, keep] != heard[keep], axis=1)
    return np.flatnonzero(errors == errors.min()).tolist()


def audit(s, routes, code, measured):
    counts = np.array([list(w) for w in code.values()], dtype=int)
    table = pack(counts, counts[:, s.across])
    rows = np.stack([measured[p] for p in code])
    if not np.array_equal(rows, table):
        raise ValueError("Late reading changed")
    distance = min(
        np.count_nonzero(rows[:j] != rows[j], axis=1).min() for j in range(1, len(rows))
    )
    witness = next(i for i, p in enumerate(code) if len(routes[p]) == 1)
    support = np.flatnonzero(rows[0] != rows[witness])
    if len(support) != 6:
        raise ValueError("Unexpected one-side support")
    if not {0, witness} <= set(closest(table, rows[0], support)):
        raise ValueError("Missing erasure tie")
    mixed = rows[0].copy()
    mixed[support[:3]] = rows[witness, support[:3]]
    if not {0, witness} <= set(closest(table, mixed, [])):
        raise ValueError("Missing substitution tie")
    for j, w in enumerate(rows):
        if closest(table, w, support[:5]) != [j]:
            raise ValueError("Five erasures")
        damaged = w.copy()
        damaged[support[:2]] = (damaged[support[:2]] + 1) % 81
        if closest(table, damaged, support[2:3]) != [j]:
            raise ValueError("Two wrong and one erased")
    return dict(
        messages=len(code),
        pairs=len(code) * (len(code) - 1) // 2,
        minimum=int(distance),
        side=list(tuple(code)[witness]),
        support=support.tolist(),
    )


def run(level, root, seed):
    s = Screen(level)
    slots = edges(s)
    parent, _ = law.tree(s, root=root)
    tree = {tuple(sorted((u, int(v)))) for u, v in enumerate(parent) if v >= 0}
    routes, code = dictionary(s, slots, tree)
    digest = sha256()
    pilot = release(s, law.opening(s, seed), root, digest)
    base = -np.sign(pilot[0]).astype(np.int8)
    h = np.arange(s.n_homes)
    t = 16 + 16 * (h % 2)
    measured = {}
    for pair, path in paths(s.n_corners, slots).items():
        op = flip(s, base, slots, path)
        if tuple(np.flatnonzero(law.votes(s, op) < 0)) != pair:
            raise ValueError("Wrong failures")
        b = release(s, op, root, digest, 33)
        measured[pair] = reports(
            (b[t - 1, h, 0] % 4).astype(int), (b[t, h] % 16).astype(int)
        )
    return dict(
        level=level,
        root=root,
        seed=seed,
        sha256=digest.hexdigest(),
        **audit(s, routes, code, measured)
    )


if __name__ == "__main__":
    print(json.dumps([run(0, 0, 14130264), run(1, 12, 14130265)], indent=2))
