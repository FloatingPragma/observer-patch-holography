"""At p=1/2 compare a four-copy simulator with every Alice product moment.

Copies 0,1 are outside. Copies 2,3 form the sink. Their flags determine
the outside indices. Outside replies steer
both the order and index of the inside queries. Word signs stay fixed.
"""

from collections import defaultdict
from itertools import product

Y = ((1, -1), (-1, 1), (1, 1), (-1, -1))


def order(offset, control):
    h = offset + int(control)
    return h, 2 * offset + 1 - h


def outside(index, flags):
    # Its own flag is ignored when deciding where to query.
    return int(flags[0] ^ flags[1] ^ (index == 1))


def sink_order(out):
    return order(2, (out[0] == 1) ^ (out[1] == -1))


def sink_index(i, out, other):
    # The first in sink_order gets 0 as 'other' regardless of success.
    return int((out[i - 2] == -1) ^ (other == 1))


def labels(record):
    out = record[:2]
    flags = tuple(bool(z) for z in record[2:])
    j = [outside(i, flags) for i in range(2)] + [None, None]
    first, second = sink_order(out)
    j[first] = sink_index(first, out, 0)
    j[second] = sink_index(second, out, record[first])
    return j


def simulate(table, rerun=True):
    def query(i, j):
        u = table[4 * i + 2 * j]
        r = u * table[4 * i + 2 * j + 1]
        return u if r == Y[i][j] else 0

    proposals = {
        s: tuple(query(i, outside(i, s)) for i in range(2))
        for s in product((False, True), repeat=2)
    }
    first, pivot = sink_order(proposals[True, True])

    def ask(i, other_sign):
        flags = tuple(h == i or bool(other_sign) for h in (2, 3))
        out = proposals[flags]
        prior = 0 if i == sink_order(out)[0] else other_sign
        return query(i, sink_index(i, out, prior))

    z = [0] * 4
    z[first] = ask(first, 1)  # pivot proposed successful, sign unused
    z[pivot] = ask(pivot, z[first])
    if rerun and not z[pivot]:
        z[first] = ask(first, 0)
    z[:2] = proposals[bool(z[2]), bool(z[3])]
    return tuple(z)


def main():
    # Negative control. Keeping the first proposal when the pivot rejects
    # instead of rerunning the other query returns a forbidden outcome.
    bad = tuple(1 - 2 * ((259 >> j) & 1) for j in range(16))
    record = simulate(bad, rerun=False)
    assert record == (0, 0, 1, 0) and labels(record)[2] == 0
    assert bad[8] == -1 and record[2] == 1
    edges = set()
    for signs in product((-1, 0, 1), repeat=4):
        for h in range(4):
            if signs[h] != 1:
                continue
            flipped = signs[:h] + (-1,) + signs[h + 1 :]
            for g in range(4):
                if signs[g] and labels(signs)[g] != labels(flipped)[g]:
                    edges.add((h, g))
    assert {h for h, g in edges} == set(range(4))
    assert (2, 3) in edges and (3, 2) in edges
    assert all(g in (2, 3) for h, g in edges)
    print("Sign dependencies", sorted(edges))
    bins = defaultdict(list)
    for label in range(2**16):
        table = tuple(1 - 2 * ((label >> j) & 1) for j in range(16))
        bins[simulate(table)].append(label)
    assert len(bins) == 81
    checks = 0
    for record, values in bins.items():
        j = labels(record)
        mass = 2 ** (12 - sum(map(bool, record)))
        assert len(values) == mass
        for settings in product(range(-1, 4), repeat=4):
            mask, expected = 0, mass
            for h, a in enumerate(settings):
                if a == -1:
                    continue
                i, b = divmod(a, 2)
                mask |= 1 << (4 * h + a)
                expected *= record[h] * Y[h][i] ** b if i == j[h] else 0
            exact = sum(1 - 2 * ((value & mask).bit_count() & 1) for value in values)
            assert exact == expected, (record, settings, exact, expected)
            checks += 1
    print("Verified", checks, "moments from 65,536 tables and 81 transcripts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
