"""An exhaustive lower bound when one ordinary pole draw supplies all axes."""

from itertools import combinations, permutations, product

from .. import network
from .cancel import local_table


# Use oriented representatives for the six axes. Flipping a pole changes
# neither verdict. Flipping a request flips the same bit for every input.
DIST = local_table()
AXES = tuple(p for p, row in enumerate(DIST) if p < row.index(6))


def sign(p, k):
    return 1 if DIST[p][k] < 3 else -1


def word(p, menu, poles):
    return tuple(sign(p, k) * sign(q, k) for q, k in zip(menu, poles, strict=True))


def test_two_missing_axes_identify_a_collision_and_the_six_menus_reduce_to_two():
    for missing in combinations(AXES, 2):
        used = sorted(set(AXES) - set(missing))
        assert len({word(p, used, used) for p in network.ports}) < 12

    # A signed relabeling preserves the signs of all triangle products.
    # Conversely, switching by the signs in one row matches every edge.
    def triangles(axes):
        return tuple(sign(i, j) * sign(j, k) * sign(i, k)
                     for i, j, k in combinations(axes, 3))

    images = [p for p in permutations(AXES) if triangles(p) == triangles(AXES)]
    assert {(p[0], p[5]) for p in images} == set(permutations(AXES, 2))


def compatible_rows(menu):
    fixed = {word(p, menu, menu): p for p in network.ports}
    assert len(fixed) == 12
    options = [[k for k in AXES if k != q] for q in menu]
    for poles in product(*options):
        if len(set(poles)) < 5:
            continue
        words = tuple(word(p, menu, poles) for p in network.ports)
        if len(set(words)) < 12:
            continue
        if all(fixed.get(w, p) == p for p, w in enumerate(words)):
            yield poles, words


def compatible_sets(menu):
    # Each bit represents a row. Reject a shared pole in a slot,
    # or the same word for distinct inputs. Count unordered sets once.
    candidates = list(compatible_rows(menu))
    slots, replies = {}, {}
    for i, (poles, words) in enumerate(candidates):
        for slot in enumerate(poles):
            slots[slot] = slots.get(slot, 0) | (1 << i)
        for p, w in enumerate(words):
            group = replies.setdefault(w, [0] * 12)
            group[p] |= 1 << i
    allowed = []
    for i, (poles, words) in enumerate(candidates):
        bad = (1 << (i + 1)) - 1
        for slot in enumerate(poles):
            bad |= slots[slot]
        for p, w in enumerate(words):
            for other, mask in enumerate(replies[w]):
                if other != p:
                    bad |= mask
        allowed.append(~bad)

    counts = [0] * 6

    def visit(size, remaining):
        counts[size] += 1
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            visit(size + 1, remaining & allowed[bit.bit_length() - 1])

    visit(0, (1 << len(candidates)) - 1)
    return counts


def test_six_slots_cannot_use_just_one_draw():
    assert compatible_sets(AXES) == [1, 1355, 93670, 177040, 1400, 0]
    assert compatible_sets(AXES[:5] + AXES[:1]) == [1, 1181, 71598, 123608, 2196, 0]
