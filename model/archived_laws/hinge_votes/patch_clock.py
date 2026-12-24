"""What do the different home and patch records weigh under fair opening sides?"""

from collections import Counter
from hashlib import sha256
import json

import numpy as np
from flint import fmpq as Q

from ..hinge import law
from ..hinge.screen import Screen
from . import kernel


def predict(screen, home, patch):
    """Second report using just the neighbours' first signed receipts and chart."""
    result = np.empty((3, 3), dtype=object)
    for k, peer in enumerate(screen.across[home]):
        side = int(screen.back[home, k])
        first = patch[peer]
        # Slot i touches corner i. The two retained words have opposite turns.
        votes = abs(first.diagonal())
        base = sum(votes * votes)
        ratio = (sum((first * first).flat) + 2 * base) / (5 * base)
        held = np.roll(votes, 1) - np.roll(votes, -1)
        reply = 2 * (first.sum(axis=1) + ratio * held) / (3 + 2 * ratio**2)
        reply -= first[:, side]
        turn = (side + k + 1 - np.arange(3)) % 3
        result[:, k] = -int(np.sign(first[0, side])) * reply[turn]
    return result


def pack(first):
    """Low 18 bits for the centre. Each +2 contributes two zeros."""
    code = 0
    for i, x in enumerate(first.flat):
        if abs(x) not in (2, 3):
            raise ValueError("Unexpected launch magnitude")
        code |= (int(x < 0) + 2 * (int(abs(x)) - 2)) << (2 * i)
    return code


def classes(offset, columns):
    """Eliminate by lowest bit. Keep one opening per joint answer and the kernel."""
    pivots = {}
    invisible = []
    for i, word in enumerate(columns):
        op = 1 << i
        while word:
            low = word & -word
            if low not in pivots:
                pivots[low] = (word, op)
                break
            image, sides = pivots[low]
            word ^= image
            op ^= sides
        else:
            invisible.append(op)
    # Force the centre to +2 throughout. Other basis vectors now change only peers.
    centre = (1 << 18) - 1
    chosen = 0
    while offset & centre:
        low = offset & -offset
        if low not in pivots:
            raise ValueError("First report impossible")
        image, op = pivots[low]
        chosen ^= op
        offset ^= image
    answers = {offset: chosen}
    for low, (image, op) in pivots.items():
        if not low & centre:
            answers.update({v ^ image: m ^ op for v, m in answers.items()})
    return answers, invisible


def missing_signs(screen, patch):
    """For the three peers return one bit only at an ambiguous pair."""
    restored = []
    for peer in screen.across[0]:
        outer = [j for j, g in enumerate(screen.across[peer]) if g != 0]
        words = patch[peer][:, outer]
        if all(abs(x) == 2 for x in words.flat) and words[0, 0] * words[0, 1] < 0:
            restored.append(int(words[0, 0] > 0))
    return tuple(restored)


def summarize(rows):
    """Compute entropy derivatives at the fair law from answer multiplicities."""
    histogram = Counter(answer for answer, _, _, _ in rows)
    restored = set()
    bins = set()
    slopes = [0, 0]
    by_vote = {}
    for answer, bits, vote, sign in rows:
        bins.add(tuple(int((x * (1 << 48) + Q(1, 2)).floor()) for x in answer))
        restored.add((answer, bits))
        count = histogram[answer]
        if count != 1 << len(bits):
            raise ValueError("Unexplained tie")
        if by_vote.get(answer, vote) != vote:
            raise ValueError("The reply lost the corner bit")
        by_vote[answer] = vote
        # The constant part of -log2 p cancels because the bias has mean zero.
        for j, bit in enumerate((vote, sign)):
            slopes[j] -= (2 * bit - 1) * (count.bit_length() - 1)
    if len(restored) != len(rows) or len(bins) != len(histogram):
        raise ValueError("Restored or rounded reports collide")
    if any(sum(row[j] for row in rows) * 2 != len(rows) for j in (2, 3)):
        raise ValueError("Unbalanced preparation")
    return dict(
        second_reports=len(histogram),
        second_reports_48=len(bins),
        with_signs=len(restored),
        multiplicities=[
            list(pair) for pair in sorted(Counter(histogram.values()).items())
        ],
        slopes_bits=[str(Q(value, len(rows))) for value in slopes],
    )


def survey():
    s = Screen(0)
    patch = [0, *map(int, s.across[0])]
    h, k = s.sides()

    def opening(mask):
        sides = [1 - 2 * ((mask >> i) & 1) for i in range(len(h))]
        return law.place(s, h, k, np.array(sides))

    def first(mask):
        words, _, _ = kernel.release(s, opening(mask), 1)
        return pack(words[0, patch])

    offset = first(0)
    columns = [first(1 << i) ^ offset for i in range(len(h))]
    answers, invisible = classes(offset, columns)
    rows = []
    digest = sha256()
    for expected, mask in sorted(answers.items()):
        for representative in (mask, mask ^ invisible[0]):
            op = opening(representative)
            rounded, entry, _ = kernel.release(s, op, 2)
            exact = kernel.independent(s, op, 0, None)
            reports = next(exact)[:, :, :3].copy()
            second = next(exact)[:, :, :3]
            if (
                not np.array_equal(reports, rounded[0])
                or pack(reports[patch]) != expected
            ):
                raise ValueError("Different first reports")
            # The first sends are integers. Only the second sends incur rounding.
            if np.any(abs(second - rounded[1]) > Q(1, 2**97)):
                raise ValueError("Different second reports")
            firsts = dict(zip(patch, reports[patch], strict=True))
            if not np.array_equal(predict(s, 0, firsts), second[0]):
                raise ValueError("Mismatch with the neighbours' forecast")
            digest.update(f"{representative:x} {entry}\n".encode())
            if representative == mask:
                # The unmatched corner in the column from home 3 to home 1 is 6.
                word = firsts[1][2, 0]
                rows.append(
                    (
                        tuple(second[0].flat),
                        missing_signs(s, firsts),
                        int(abs(word)) - 2,
                        int(word > 0),
                    )
                )
    return dict(
        level=0,
        patch=patch,
        sides=len(h),
        conditional_reports=len(answers),
        unseen_bits=len(invisible),
        sha256=digest.hexdigest(),
        **summarize(rows),
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
