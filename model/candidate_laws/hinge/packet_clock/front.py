"""An address-free reader of the first disturbance on a prepared Hinge patch."""

from hashlib import sha256
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .field import align, unfold
from .field_replay import recorded_edge
from .motion import CENTRE, LINKS
from .propagation import release

HOMES = (3855, 4995, 5055)
SEED = 14130180


def read(words):
    """Read consecutive triples in cyclic order, with unknown first index and gain."""
    w = np.asarray(words, dtype=object)
    y = w[8:] - 12 * w[6:-2] + 70 * w[4:-4] - 972 * w[2:-6] + 6561 * w[:-8]
    loud = np.flatnonzero(y.any(axis=1))
    if not len(loud):
        return None
    j = int(loud[0])
    if not j or j + 2 >= len(y):
        return None
    active = np.flatnonzero(y[j])
    if len(active) != 1:
        return None
    a, b, c = np.roll(y[j : j + 3], 2 - int(active[0]), axis=1)
    unit = a[2]
    if b[0] or b[1] or abs(b[2]) != 2 * abs(unit):
        return None
    if tuple(c[:2]) == (6 * unit, -2 * unit):
        bit = 0
    elif tuple(c[:2]) == (-2 * unit, 6 * unit):
        bit = 1
    else:
        return None
    index, r = divmod(c[2] + 16 * unit, 24 * unit)
    if r or index < 2:
        return None
    return bit, 8 * int(index)


def settings(s):
    # The largest causal disk contains the two smaller ones.
    patch = unfold(s, HOMES[-1], 32, origin=(8, -16, 0, 1))
    assert patch[CENTRE][:4] == (0, 0, 0, 0)
    for n, h in enumerate(HOMES, 2):
        assert patch[h][:3] == (2 * n, -4 * n, 0)
        assert patch[h][-1] + 8 * n == 32
    # Include every other single reversed tree side near the transmitter.
    small = unfold(s, CENTRE, 3)
    par, _ = law.tree(s)
    kids = np.flatnonzero(par >= 0)
    homes, k = s.slot(kids, par[kids])
    edges = [
        (int(h), int(j))
        for h, j in zip(homes, s.across[homes, k], strict=True)
        if h in small and j in small
    ]
    others = sorted(e for e in edges if e not in LINKS)
    assert len(others) == 5 and all(link in edges for link in LINKS)
    return patch, others


def prepare(s, patch, seed):
    digest = sha256()
    target = targets(s, "hinge")
    pilot = release(s, law.opening(s, seed), target, False, 1, digest)
    base = -np.sign(pilot[0]).astype(np.int8)
    frame, conflicts = align(s, patch, base)
    assert not conflicts
    code = 0 if seed == SEED else int(law.splitmix(seed, 1)[0]) % 256
    change = np.ones(s.n_homes, dtype=np.int8)
    for h, (x, y, side, _, _) in patch.items():
        bit = 4 * side + 2 * (y % 2) + x % 2
        change[h] = frame[h] * (-1 if (code >> bit) & 1 else 1)
    setup = base * change[:, None] * change[s.across]
    return setup, base, code, digest


def inspect(book, seed):
    answers = []
    for h in HOMES:
        # The reader never gets h, the deletion count, a comparison book or the seed.
        words = book[:, h]
        answer = read(words)
        for start in range(5):
            for turn in range(3):
                gain = (seed % 137 + start + turn + 1) * (-1) ** (turn + start)
                test = gain * np.roll(words[start:], turn, axis=1)
                assert read(test) == answer
                reflected = None if answer is None else (1 - answer[0], answer[1])
                assert read(test[:, ::-1]) == reflected
        if answer is not None:
            # First complete successful prefix. This index stays outside the reader.
            end = next(
                n for n in range(11, len(words) + 1) if read(words[:n]) is not None
            )
            answers.append([*answer, end])
        else:
            answers.append(None)
    return answers


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch, others = settings(s)
    results = {}
    for seed in range(SEED, SEED + 3):
        setup, raw, code, digest = prepare(s, patch, seed)
        experiments = [(setup, edge) for edge in (*LINKS, None)]
        if seed == SEED + 1:
            experiments.extend((setup, e) for e in others)
            experiments.extend((raw, e) for e in LINKS)
        for opening, edge in experiments:
            label = "irregular" if opening is raw else str(code)
            side = "blank" if edge is None else "-".join(map(str, edge))
            book, sha = recorded_edge(
                s, opening, targets(s, "hinge"), 32, digest.copy(), edge
            )
            results[f"{seed}-{label}-{side}"] = dict(
                sha256=sha, answers=inspect(book, seed)
            )
            del book
    return results


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
