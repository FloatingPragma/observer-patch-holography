"""Cross-check three positive/negative controls with high-precision decimal triangle construction."""

from decimal import Decimal as D, localcontext
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def calculate():
    source = json.loads((HERE / "inputs.json").read_bytes())
    result = json.loads((HERE / "results.json").read_bytes())["assignment"]
    phi = (1 + D(5).sqrt()) / 2
    m = {0: D(0), 1: D(1), -1: D(-1), 2: phi, -2: -phi}

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    def unit(a):
        n = dot(a, a).sqrt()
        return tuple(x / n for x in a)

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def cross(a, b):
        return tuple(
            a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
            for i in range(3)
        )

    vectors = [
        unit([m[x] for x in p]) for p in source["geometric_literals"]["BASE_VERTICES"]
    ]
    faces = source["geometric_literals"]["BASE_FACES"]

    @lru_cache(None)
    def peer(level, face, s):
        if not level:
            return (
                source["root_neighbors"][face][s],
                source["root_reverse_slots"][face][s],
            )
        block, child = divmod(face, 4)
        if child == 3:
            return 4 * block + (s + 1) % 3, 1
        if s == 1:
            return 4 * block + 3, (child + 2) % 3
        parent_slot = (child + 2) % 3 if s == 2 else child
        other, back = peer(level - 1, block, parent_slot)
        return (4 * other + back, 0) if s == 2 else (4 * other + (back + 1) % 3, 2)

    @lru_cache(None)
    def centre(cell):
        root = cell >> 404
        a, b, c = (vectors[i] for i in faces[root])
        if dot(a, cross(b, c)) < 0:
            b, c = c, b
        for depth in range(201, -1, -1):
            child = (cell >> (2 * depth)) & 3
            ab, bc, ca = unit(add(a, b)), unit(add(b, c)), unit(add(c, a))
            a, b, c = ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))[child]
        return unit(add(add(a, b), c))

    count = 0
    for name, both in result["witness_score_matrices"].items():
        for end in both:
            address = int(end["address"])
            me = centre(address)
            scale = D(end["decimal_denominator"])
            ref = (D(1), D(0), D(0)) if abs(me[2]) > D(".9") else (D(0), D(0), D(1))
            horizontal = unit(cross(ref, me))
            vertical = cross(me, horizontal)
            scores = []
            for s in range(3):
                ray = unit(sub(centre(peer(202, address, s)[0]), me))
                local = tuple(dot(ray, t) for t in (horizontal, vertical, me))
                table = [dot(local, direction) for direction in vectors]
                for val, (lo, hi) in zip(
                    table, end["three_by_twelve_source_score_bounds"][s]
                ):
                    if not D(lo) / scale <= val <= D(hi) / scale:
                        raise ValueError(
                            "Independent angular score outside displayed enclosure"
                        )
                    count += 1
                scores.append(table)
            winning = max(
                permutations(range(12), 3),
                key=lambda ids: sum(scores[j][k] for j, k in enumerate(ids)),
            )
            if list(winning) != [ports[0] for ports in end["all_selected_ports"]]:
                raise ValueError(f"Changed optimum at {name}")
    return count


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 215
        print(
            calculate(),
            "independent decimal scores enclosed; all six cell assignments agree",
        )
