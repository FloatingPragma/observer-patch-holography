"""Which difference histories can a change counter distinguish?"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from ..janus_carry.reader import reduce_row
from . import paired, reader, trial, law


def nullspace(rows):
    basis = paired.span(rows)
    out = []
    for i in range(80):
        if i not in basis:
            x = 1 << i
            for j, (r, _) in sorted(basis.items()):
                x |= ((x & r).bit_count() % 2) << j
            out.append(x)
    return out


def elements(generators):
    words = [0]
    for v in generators:
        words.extend([x ^ v for x in words])
    return words


def hidden(near, u):
    fast, stored = reader.transfer(near, u)
    return nullspace(fast + stored)


def bounds():
    near = trial.neighbours(1)
    # Once per nonconstant mask up to a global reversal.
    counts = Counter()
    small = []
    for d in elements(hidden(near, 0)):
        if not d or d & 1:
            continue
        rows = reader.transfer(near, d)[1]
        k = len(paired.span(rows))
        counts[k] += 1
        if k == 18:
            small.append(rows)
    upper = sum(Fraction(count, 1 << r) for r, count in counts.items())
    lower = Fraction(len(small), 1 << 18) - sum(
        Fraction(1, 1 << len(paired.span(a + b))) for a, b in combinations(small, 2)
    )
    return counts, lower, upper


def solve(equations):
    """Solve against actual readings, keeping the entire affine set."""
    basis = {}
    for row, value in equations:
        r, v = reduce_row(basis, row, value)
        if r:
            basis[r.bit_length() - 1] = r, v
        elif v:
            return []
    free = [1 << i for i in range(80) if i not in basis]
    if len(free) > 12:
        raise ValueError("More than 4096 alternatives")
    words = elements(free)
    for j, (r, b) in sorted(basis.items()):
        words = [x | ((((x & r).bit_count() % 2) ^ b) << j) for x in words]
    return words


def apply(rows, vector):
    out = []
    for row in rows:
        bit = 0
        while row:
            i = row.bit_length() - 1
            bit ^= vector[i]
            row ^= 1 << i
        out.append(bit)
    return out


def forms(near, u, delta=()):
    """Rows for every unknown launch bit in parallel. Stop at local word 7."""
    fast, stored = reader.transfer(near, u)
    q = [reader.coupling(near, d) for d in delta]
    matrix = [[1 << i for i in range(80)]]
    history = [0] * 80
    for t in range(7):
        prior = matrix[t - 1] if t else matrix[0]
        out = [
            x ^ y ^ z
            for x, y, z in zip(
                prior, apply(fast, matrix[t]), apply(stored, history), strict=True
            )
        ]
        if delta:
            for j in range(t):
                for i, v in enumerate(apply(q[j], matrix[t - 1 - j])):
                    out[i] ^= v
        matrix.append(out)
        history = [x ^ y for x, y in zip(history, matrix[t], strict=True)]
    return matrix


def contrast_rows(near, group, delta, signal):
    for t in range(1, 8):
        for h in group:
            row = 0
            for r in range(t):
                d = delta[t - 1 - r]
                for i, j in combinations(near[h], 2):
                    if d >> i & 1:
                        row ^= signal[r][j]
                    if d >> j & 1:
                        row ^= signal[r][i]
            yield t, h, row


def reconstruct(group, u, ticks, words):
    """No copies of the launch, no supplementary readings or full logs."""
    near = trial.neighbours(1)
    free = forms(near, u)
    ds = solve((free[t][h] ^ free[t - 1][h], v) for (t, h), v in ticks.items())
    options = []
    for d in ds:
        delta = (d,) + reader.free(near, u, d, 7)
        equations = contrast_rows(near, group, delta, forms(near, u, delta))
        fits = solve(
            (row, words[t, h] ^ (delta[t] >> h & 1)) for t, h, row in equations
        )
        options.extend((d, a) for a in fits)
    return len(ds), options


def measure(early):
    """early maps the group's addresses to local entries ending at word 7."""
    opening = {}
    ticks = {}
    words = {}
    for h, log in early.items():
        if len(log) != 9:
            raise ValueError("Expected through word seven")
        for entry in log:
            for j, word in entry.new:
                b = law.products(word)[0]
                if opening.setdefault(j, b) != b:
                    raise ValueError("Opening disagreement")
        previous = None
        for t, entry in enumerate(log[2:], 1):
            word = entry.reply
            a, b = law.products(word)
            if t > 1:
                ticks[t, h] = previous ^ a ^ b
            previous = a ^ b
            s = 1
            for i in range(3):
                x, y = word[i], word[i + 3]
                s *= x.x * y.x * law.network.side(x.q, y.q)
            words[t, h] = int(s < 0)
    if len(opening) != 80:
        return None
    return sum(v << h for h, v in opening.items()), ticks, words


def infer(early):
    measured = measure(early)
    if measured is None:
        return None
    u, ticks, words = measured
    group = tuple(early)
    change_count, options = reconstruct(group, u, ticks, words)
    remaining, control = reconstruct(group, 0, ticks, words)
    observed = {}
    if options:
        d, a = options[0]
        if (
            set(options) == {(d, a ^ r) for r in (0, d, paired.ALL, d ^ paired.ALL)}
            and len(options) == 4
        ):
            diff = (d,) + reader.free(trial.neighbours(1), u, d, 7)
            choices = {}
            for t in range(1, 8):
                for h in sorted(group):
                    choices.setdefault(diff[t] >> h & 1, (t, h))
            for t, h in choices.values():
                observed[t, h] = law.products(early[h][t + 1].reply)[0]
    return u, change_count, options, remaining, len(control), observed


def prefix(books, group):
    """Keep delivered openings. Drop all other relays and both initial replies."""
    return {
        h: tuple(
            entry._replace(received=(), reply=entry.reply if i >= 2 else None)
            for i, entry in enumerate(books[h][:9])
        )
        for h in group
    }


def score(books):
    reports = [infer(prefix(books, group)) for group in paired.GROUPS]
    stats = Counter(releases=1, groups=3)
    # From here on the full books score the reports.
    u, first, second = trial.signals(books)
    actual = first[0] ^ second[0], first[0]
    measured, _ = paired.observe(books)
    agreed = []
    for i, report in enumerate(reports):
        if report is None:
            continue
        opening, count, options, remaining, control, extra = report
        stats["opening"] += int(opening == u)
        stats["two_differences"] += int(count == 2)
        stats["four_launches"] += int(len(options) == 4 and actual in options)
        stats["uniform_tick_rejected"] += int(not remaining)
        stats["uniform_rejected"] += int(not control)
        agreed.append(set(options))
        if len(extra) != 2:
            continue
        by_launch = {(d, a): paired.response(d, a, opening) for d, a in options}
        projections = {(delta, c) for c, _, delta in by_launch.values()}
        if len(projections) != 1:
            continue
        delta, c = projections.pop()
        target = paired.window(paired.GROUPS[(i + 1) % 3], 8, 10)
        stats["targets"] += target.bit_count()
        stats["contrast_misses"] += ((measured ^ c) & target).bit_count()
        error = delta ^ paired.pack(first[1:]) ^ paired.pack(second[1:])
        stats["change_misses"] += ((error ^ (error << 80)) & target).bit_count()
        fits = [
            key
            for key, (_, a, _) in by_launch.items()
            if all(a >> (80 * (t - 1) + h) & 1 == v for (t, h), v in extra.items())
        ]
        if len(fits) != 1:
            continue
        stats["resolved"] += int(fits[0] == actual)
        a = by_launch[fits[0]][1]
        stats["product_targets"] += 2 * target.bit_count()
        stats["product_misses"] += (
            (a ^ paired.pack(first[1:])) & target
        ).bit_count() + ((a ^ delta ^ paired.pack(second[1:])) & target).bit_count()
    stats["unanimous"] += int(len(agreed) == 3 and agreed[0] == agreed[1] == agreed[2])
    return stats


RECORD = Path(__file__).with_name("free.json")


def run():
    batch = trial.Batch(1, 14623000)
    totals = Counter()
    for _ in range(24):
        totals.update(score(batch.book()))
    return batch.receipt(totals)


if __name__ == "__main__":
    RECORD.write_text(json.dumps(run(), indent=2) + "\n", encoding="utf-8")
