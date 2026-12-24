"""Classical decoding of initial corner votes with whole receiver faults."""

from itertools import combinations
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_ratio.agreement import switched
from . import kernel, prepare


def labels(s):
    """The two shared endpoints match. The remaining endpoint crosses the edge."""
    recipient = np.arange(3)[None, :, None]
    return s.homes[
        s.across[:, None, :], (s.back[:, None, :] + 1 + np.arange(3) - recipient) % 3
    ]


def closest(s):
    copies = [set() for _ in range(s.n_corners)]
    pairs = set()
    for h, peers in enumerate(s.across):
        corners = sorted(set(map(int, s.homes[peers].flat)))
        for v in corners:
            copies[v].add(h)
        pairs.update(combinations(corners, 2))
    distance, i, j = min((len(copies[a] | copies[b]), a, b) for a, b in pairs)
    if 2 * min(map(len, copies)) <= distance:
        raise ValueError("Check disjoint sets too")
    return distance, i, j, copies[i], copies[j]


def decode(s, words, budget):
    """All compatible even sets of marks. One bad receiver costs one, regardless of lanes."""
    if words.shape != (s.n_homes, 3, 3):
        raise ValueError("Expected one triple at each of three contacts per home")
    disagree = [[set(), set()] for _ in range(s.n_corners)]
    for h, (row, indices) in enumerate(zip(abs(words), labels(s), strict=True)):
        for v, value in zip(indices.flat, row.flat, strict=True):
            for bit in (0, 1):
                if value != 2 + bit:
                    disagree[v][bit].add(h)

    # Propagate forced choices before branching on ambiguous copies.
    forced = set()
    bad = set()
    pending = []
    for v, (zeros, ones) in enumerate(disagree):
        if len(zeros) > budget:
            forced.add(v)
            bad.update(ones)
        elif len(ones) > budget:
            bad.update(zeros)
        else:
            pending.append(v)

    def visit(i, marks, errors):
        if len(errors) > budget:
            return
        if i == len(pending):
            if len(marks) % 2 == 0:
                yield frozenset(marks)
            return
        v = pending[i]
        zeros, ones = disagree[v]
        yield from visit(i + 1, marks, errors | zeros)
        yield from visit(i + 1, marks | {v}, errors | ones)

    return list(visit(0, forced, bad))


def signed_one(s, words):
    """Resolve at most one arbitrary bad block, else fail outside every radius-one ball."""
    masks = decode(s, words, 1)
    if len(masks) != 1:
        raise ValueError("No compatible corner pattern")
    q = np.full(s.n_corners, 2, dtype=int)
    q[list(masks[0])] = 3
    magnitudes = q[labels(s)]
    local = -np.sign(words[:, 0, :]).astype(int)
    remote = -local[s.across, s.back]
    mismatch = np.argwhere(local != remote)
    # A disputed edge touches the faulty block. If no edge disagrees, every
    # orientation has an honest copy under the one-fault assumption.
    if len(mismatch):
        h, k = mismatch[0]
        candidates = [h, s.across[h, k]]
    else:
        candidates = [None]
    for h in candidates:
        signs = local.copy()
        if h is not None:
            signs[h] = remote[h]
        if (
            np.any(abs(signs) != 1)
            or np.any(signs != -signs[s.across, s.back])
            or np.any(law.votes(s, signs) != 1)
        ):
            continue
        corrected = -magnitudes * signs[:, None, :]
        if len(changed(corrected, words)) <= 1:
            return corrected
    raise ValueError("No signed book within one fault")


def changed(left, right):
    return np.flatnonzero(np.any(left != right, axis=(1, 2))).tolist()


def experiment(level):
    seed = 14130400 + level
    s = Screen(level)
    distance, i, j, a, b = closest(s)
    first = law.opening(s, seed)
    data, base, _ = kernel.release(s, first, 1)
    words = data[0]
    [marks] = decode(s, words, 0)
    other = marks ^ {i, j}
    mask = np.zeros(s.n_corners, dtype=bool)
    mask[list(other)] = True
    op = prepare.prescribe(s, -np.sign(words[:, 0, :]).astype(int), mask)
    second, altered, _ = kernel.release(s, op, 1)
    signs, flipped, _ = kernel.release(s, switched(s, first, [0]), 1)
    targets = sorted(a) + sorted(b - a)
    if (
        changed(words, second[0]) != sorted(targets)
        or decode(s, second[0], 0) != [other]
        or len(targets) != distance
    ):
        raise ValueError("Wrong support for changing two votes")
    t = (distance - 1) // 2
    mixed = words.copy()
    mixed[targets[:t]] = second[0, targets[:t]]
    if t * 2 <= len(a) or decode(s, mixed, t) != [marks]:
        raise ValueError("Expected to undo a wrong majority")
    mixed[targets[t]] = second[0, targets[t]]
    tied = decode(s, mixed, t + 1)
    if not {marks, other}.issubset(tied):
        raise ValueError("Lost a nearest alternative")

    support = changed(words, signs[0])
    if len(support) != 4 or np.any(abs(words) != abs(signs[0])):
        raise ValueError("Sign-only control changed magnitudes or distance")
    for h in support:
        bad = words.copy()
        bad[h] = signs[0, h]
        if np.any(signed_one(s, bad) != words):
            raise ValueError("Failed to repair a signed report")
    bad = words.copy()
    bad[support[:2]] = signs[0, support[:2]]
    if len(changed(bad, words)) != 2 or len(changed(bad, signs[0])) != 2:
        raise ValueError("Missing signed tie")
    return dict(
        level=level,
        seed=seed,
        base=base,
        two_votes=altered,
        one_home=flipped,
        corners=[i, j],
        unsigned_distance=distance,
        replaced=targets[:t],
        majority_at_i=[t, len(a) - t],
        additional_for_tie=targets[t],
        compatible=len(tied),
        unsigned_support=sorted(targets),
        signed_support=support,
    )


def survey():
    return [experiment(level) for level in range(5)]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
