"""Test the placement of a reported word against its independently predicted return."""

from collections import Counter
import json

from ..hinge import law
from ..hinge.screen import Screen
from .align import extend, interpretations
from .replay import digest, execute, independent, reversed_rank


def series(s, x, home, lane, start):
    return x[start : start + 7, s.across[home, lane], s.back[home, lane]]


def returns(triples, lane, other_books, matches):
    """Orient the reverse link by reciprocity. No target returns in other_books."""
    other = {0, 1, 2} - {lane}
    if set(other_books) != other:
        raise ValueError("Need both other listeners")
    a, b = [set(interpretations(triples, i, other_books[i])) for i in sorted(other)]
    outcomes = {}
    for slots, sign in matches:
        outcomes[slots, sign] = {
            tuple(sign * (triples[j, lane] - values[j]) for j in slots)
            for _, values in a & b
        }
    return outcomes


def trial(level, seed, reserved):
    s = Screen(level)
    op = law.opening(s, seed)
    root, rank, length = (7, reversed_rank(s), 9) if reserved else (0, None, 8)
    x = execute(s, op, root, rank, length=length)
    independent(s, op, root, rank, x)
    stats = Counter()
    unresolved = []
    example = None
    for h in range(s.n_homes):
        for i in range(3):
            start = (h + i) % 3 if reserved else 0
            j, k = s.across[h, i], s.back[h, i]
            triples = x[start : start + 6, j]
            alternatives = interpretations(x[1:5, h], i, triples[:, k])
            matches = {m for options in alternatives.values() for m in options}
            if not reserved and len(matches) == 1:
                continue
            other_books = {v: series(s, x, j, v, start) for v in range(3) if v != k}
            results = returns(triples, k, other_books, matches)
            # The first two words overlap the home window. Only they can
            # select placements before predicting the last two.
            overlap = tuple(x[3:5, h, i])
            supported = {
                match
                for match, ys in results.items()
                if any(y[:2] == overlap for y in ys)
            }
            tails = {
                y[2:] for match in supported for y in results[match] if y[:2] == overlap
            }
            stats["unique_tail"] += len(tails) == 1
            truth = tuple(x[3:7, h, i])
            stats["exact_tail"] += tails == {truth[2:]}
            if not reserved:
                earlier = {
                    match
                    for reading, options in alternatives.items()
                    for match in extend(
                        reading, x[0, h], x[1, h], i, triples[:, k], options
                    )
                }
                joint = {pos for pos, sign in earlier & supported}
                stats["earlier_and_overlap"] += joint == {(2, 3, 4, 5)}
            true_slots = tuple(range(2 - start, 6 - start))
            stats["links"] += 1
            stats["initial_ties"] += len(matches) > 1
            stats["one_return_per_match"] += bool(results) and all(
                len(ys) == 1 for ys in results.values()
            )
            keep = {pos for (pos, _), ys in results.items() if truth in ys}
            false = truth[:-1] + (truth[-1] + 1,)
            stats["wrong_word_rejected"] += all(
                false not in ys for ys in results.values()
            )
            stats["exact_placement"] += keep == {true_slots}
            stats["before_tail"] += {pos for pos, _ in supported} == {true_slots}
            if keep != {true_slots}:
                unresolved.append(f"{h}.{i}")
            if (h, i) == (259, 0) and level == 2 and seed == 14130156:
                example = {
                    "predictions": {
                        str(pos[0] + 1): sorted(str(y[0]) for y in ys)
                        for (pos, _), ys in sorted(results.items())
                    },
                    "received": str(truth[0]),
                }
    return dict(
        sha256=digest(x),
        deliveries=length,
        counts=dict(stats),
        unresolved=unresolved,
        example=example,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return {
        f"{level}-{seed}": trial(level, seed, seed == 14130158)
        for level in range(3)
        for seed in (14130156, 14130157, 14130158)
    }


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
