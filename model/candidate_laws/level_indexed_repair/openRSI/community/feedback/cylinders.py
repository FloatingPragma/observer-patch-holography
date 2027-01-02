"""Exact disjointness, insertion failures and a two-copy converse test."""

from itertools import combinations, product


def branch(z):
    # The three nonintersecting edges leave 000 and 111 unused.
    flags = tuple(map(bool, z))
    for i, partner in enumerate((3, 4, 3)):
        if not flags[(i + 1) % 3] and flags[(i + 2) % 3]:
            return i, partner, 7 - partner
    return None


def labels(z, wrong=False):
    """Return (index, word sign) including a label on each failure."""
    result = [(0, 1)] * 5
    edge = branch(z)
    if edge is None:
        return result
    a, b, c = edge
    parity = bool(z[a]) ^ bool(z[b])
    result[c] = (0, -1 if parity else 1)
    v = bool(z[c]) ^ parity
    source, target = (b, a) if v else (a, b)
    result[target] = (int(z[source] != -1), 1)
    if wrong:
        # Invalid shortcut. Replace every failure index by the one the
        # policy would use if promoted to success with all other signs fixed.
        for h, value in enumerate(z):
            if not value:
                promoted = z[:h] + (1,) + z[h + 1 :]
                result[h] = labels(promoted)[h]
    return result


def blocks(z, pairs):
    # Each relevant table bit has its own position, R then U.
    mask = bits = 0
    for h, (value, (j, xi)) in enumerate(zip(z, pairs)):
        position = 4 * h + 2 * j
        mask |= 1 << position
        bits |= int((xi if value else -xi) > 0) << position
        if value:
            mask |= 2 << position
            bits |= int(value > 0) << (position + 1)
    return mask, bits


def check_partition(wrong=False):
    cylinders = {}
    total = 0
    for z in product((-1, 0, 1), repeat=5):
        mask, bits = blocks(z, labels(z, wrong))
        assert mask.bit_count() == 5 + sum(map(bool, z))
        total += 1 << (20 - mask.bit_count())
        cylinders[z] = mask, bits
    assert total == 1 << 20
    conflicts = 0
    for (mask, bits), (other, value) in combinations(cylinders.values(), 2):
        conflicts += not (mask & other & (bits ^ value))
    return conflicts


def check_pivots():
    outgoing, poisoned = set(), set()
    for h in range(5):
        for z in product((-1, 0, 1), repeat=5):
            if z[h] != 1:
                continue
            for i, value in enumerate(z):
                if i == h or value != 1:
                    continue
                flipped = z[:i] + (-1,) + z[i + 1 :]
                if labels(flipped)[h] == labels(z)[h]:
                    continue
                outgoing.add(i)

                # Freeze R_h=(+1,-1), both U_h=1. Then insert h.
                def reduced(record):
                    j, xi = labels(record)[h]
                    accept = (1, -1)[j] == xi
                    full = record[:h] + (int(accept),) + record[h + 1 :]
                    return labels(full)[i]

                if reduced(z) != reduced(flipped):
                    poisoned.add(h)
    assert outgoing == poisoned == set(range(5))


def check_converse():
    # Two copies, index 1 on joint success, index 0 on singleton success.
    # The forced failures for the empty record both use index 0.
    empty = blocks((0, 0), [(0, 1), (0, 1)])
    both = blocks((1, 1), [(1, 1), (1, 1)])
    assert not empty[0] & both[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert check_partition() == 0
    print("243 records, 29,403 disjoint pairs covering 1,048,576 tables.")
    check_pivots()
    check_converse()
    bad = check_partition(wrong=True)
    assert bad == 288
    print("No pivot at any of five copies. Promotion shortcut overlaps", bad, "pairs.")
