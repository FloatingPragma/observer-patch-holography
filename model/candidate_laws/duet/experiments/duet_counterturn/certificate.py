"""Independent fixed-contact audit with real ball arithmetic."""

from collections import defaultdict, Counter
from math import comb
from flint import arb, ctx
from . import reader, release


def active(book, indices, source, price):
    for i in indices:
        marks = book.questions[i, source]
        if book.moves[i, source] != 0 or marks[price] != marks.sum():
            continue
        s = 2 * int(book.settings[i]) - 1
        n = int(book.ticks[i, source, price])
        yield s, int(marks.sum()), (1 - 2 * source) * n, i


def estimated():
    book = reader.read()
    steps = []
    for j in (0, 1):
        yes = int(book.ticks[: release.COPIES, :, j].sum())
        all_marks = int(book.questions[: release.COPIES, :, j].sum())
        steps.append((arb(all_marks) / yes).log())
    return steps[0], 3 * steps[1] - 2 * steps[0]


def response(theta, s, n):
    return (n * theta + s * arb.pi() / 12).cos() ** 2


def conditional(arm):
    _, rate = estimated()
    book = reader.read(True)
    rows = defaultdict(list)
    for source in (0, 1):
        lo = source * release.WAIT_COPIES
        for s, q, n, i in active(book, range(lo, lo + release.WAIT_COPIES), source, 3):
            y = int(book.tags[arm, i, source])
            rows[source, s, q].append((response(rate, s, n), y))
    # Coefficient by backward recurrence. Keep all groups, even with no contrast.
    value = arb(1)
    for group in rows.values():
        hits = sum(y for _, y in group)
        if hits == 0 or hits == len(group):
            continue
        a = [arb(1)] + [arb(0)] * hits
        word = arb(1)
        for i, (p, y) in enumerate(group):
            for j in range(min(i + 1, hits), 0, -1):
                a[j] = p * a[j - 1] + (1 - p) * a[j]
            a[0] *= 1 - p
            word *= p if y else 1 - p
        value *= word * comb(len(group), hits) / a[-1]
    return value.log()


def stationary(pressure):
    book = reader.read(True) if pressure else reader.read()
    indices = (
        range(release.WAIT_COPIES)
        if pressure
        else range(3 * release.COPIES, 4 * release.COPIES)
    )
    counts = Counter()
    for s, _, n, i in active(book, indices, 0, 3 if pressure else 0):
        counts[(s, n, int(book.tags[1, i, 0]))] += 1

    def likelihood(theta, bound):
        total = arb(1)
        for (s, n, y), m in counts.items():
            p = response(theta, s, n)
            p = p if y else 1 - p
            if bound:
                p = p.upper()
                if not p < 1:
                    continue
            total *= p**m
        return total

    target = likelihood(estimated()[int(pressure)], False)
    assert target > 0
    # Certify conservative outside cutoffs directly. Include both ends
    # of a whole period, without a sampled-frequency assumption.
    left, right = ("0.112", "0.125") if pressure else ("0.013", "0.033")
    stack = [(-arb.pi() / 2, arb(left)), (arb(right), arb.pi() / 2)]
    cells = 0
    while stack:
        lo, hi = stack.pop()
        mid = (lo + hi) / 2
        cells += 1
        if likelihood(lo.union(hi), True) * 200 < target:
            continue
        if hi - lo < arb("1e-10"):
            raise ValueError("Angle not excluded by the data")
        stack.extend([(lo, mid), (mid, hi)])
    return sum(counts.values()), cells, (left, right)


def verify():
    with ctx.workprec(144):
        changed = conditional(1)
        native = conditional(0)
        assert arb("37.58") < changed < arb("37.60")
        assert arb("-66.52") < native < arb("-66.50")
        return [str(changed), str(native), stationary(False), stationary(True)]


if __name__ == "__main__":
    print(verify())
