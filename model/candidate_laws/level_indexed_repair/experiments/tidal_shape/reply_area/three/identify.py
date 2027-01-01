"""How much of X's own book predicts Y's registered comparison table?"""

from collections import Counter, defaultdict


def repeated(d, tour):
    """Community's parity of consecutive reports of Y pointing at X."""
    pays = [d[3][s[3]] == 0 for s in tour]
    return sum(a and b for a, b in zip(pays, pays[1:] + pays[:1], strict=True)) % 2


def counts(t):
    return Counter(map(len, t.values()))


def window_dictionary(predictors, size):
    lookup = {}
    for word, answers in predictors.items():
        (answer,) = answers
        twice = word + word
        for start in range(0, len(word), 2):
            part = twice[start : start + 2 * size]
            if lookup.setdefault(part, answer) != answer:
                return None
    return lookup


def build(d, slots, orbits, table, words, cyclic):
    """No short-run books, opening labels or credits enter this construction."""
    contacts = [[i if i < 12 else -1 for i in a] for a in d[:12]]
    remaining = orbits["openings"](contacts)
    tab, plus, seq, own = (defaultdict(set) for _ in range(4))
    for _ in range(126):
        u = start = next(iter(remaining))
        tour = []
        for _ in range(865):
            remaining.remove(u)
            tour.append(u)
            u = orbits["advance"](contacts, u, 1)
        assert u == start
        x, y = (frozenset(table(tour, c).items()) for c in (0, 3))
        bit = repeated(d, tour)
        tab[x].add(y)
        plus[x, bit].add(y)
        w = words(tour, d, slots)
        assert len(w[0]) == 966 and len(w[3]) == 432
        seq[cyclic(w[0])].add(y)
        own[cyclic(w[3])].add(y)
    assert not remaining
    assert counts(tab) == {1: 78, 2: 3} and counts(plus) == {1: 84}
    assert counts(seq) == {1: 56} and counts(own) == {14: 4}
    assert window_dictionary(seq, 155) is None
    index = window_dictionary(seq, 156)
    assert index is not None
    # Each Y rhythm owns a disjoint set of fourteen possible tables.
    groups = {key: sorted(answers, key=sorted) for key, answers in own.items()}
    labels = {y: j for group in groups.values() for j, y in enumerate(group)}
    assert len(labels) == 56 and max(labels.values()) == 13
    return plus, index, groups, labels


def test_registered(data, tour, d, words, table):
    plus, index, groups, labels = data
    x, y = (frozenset(table(tour, c).items()) for c in (0, 3))
    assert plus[x, repeated(d, tour)] == {y}
    # Only the last 156 pairs from X enter the second lookup.
    window = bytes.fromhex(words[0])[-312:]
    assert index[window] == y

    def pairs(c, first, last):
        tape = bytes.fromhex(words[c])
        at = [i for i, v in enumerate(tape) if v >= 3]
        start = at[first - 1]
        stop = at[last - 1] + 2
        assert stop <= len(tape) and stop - start == 2 * (last - first + 1)
        assert all(
            x >= 3 and z < 3
            for x, z in zip(tape[start:stop:2], tape[start + 1 : stop : 2], strict=True)
        )
        return tape[start:stop]

    # Fixed own receipt numbers, no start phase, credit or other book.
    sent = labels[index[pairs(0, 501, 656)]]
    code = f"{sent:04b}"
    assert len(code) == 4
    local = pairs(3, 151, 366)
    key = min(local[i:] + local[:i] for i in range(0, len(local), 2))
    assert groups[key][int(code, 2)] == y
