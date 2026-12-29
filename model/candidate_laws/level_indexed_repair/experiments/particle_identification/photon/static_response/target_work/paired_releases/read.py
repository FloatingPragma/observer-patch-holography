"""Price paired releases and predict their terminal deposits from single-source books."""

from collections import Counter, deque
from fractions import Fraction
import gzip
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OPENINGS = list(product(range(3), repeat=6))
PAIRS = list(combinations_with_replacement(range(6), 2))
CHECKS = list(range(0, 729, 73))


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def audit():
    data = load("books.json.gz")
    sites, chart = data["sites"], data["chart"]
    assert len(sites) == len(set(sites)) == 24
    doors = [chart[str(u)][0] for u in sites]
    payers = [chart[str(u)][1] for u in sites]
    fixed = []
    for i in range(6):
        assert set(doors[i]) == {sites[(i - 1) % 6], sites[(i + 1) % 6], sites[6 + i]}
        assert set(doors[6 + i]) == {sites[i], *sites[12 + 2 * i : 14 + 2 * i]}
        fixed.append(doors[6 + i].index(sites[12 + 2 * i]))
    fixed.extend(doors[i].index(sites[6 + (i - 12) // 2]) for i in range(12, 24))

    def verify_bound(opening, source=None):
        grants = [1] * 6 if source is None else [2 * int(i == source) for i in range(6)]
        balance = [1 + g for g in grants] + [0] * 18
        bound = [3] * 6 + [0] * 18
        if source is not None:
            bound[source] += 1
            if doors[source][opening[source]] == sites[6 + source]:
                bound[6 + source] = 1
        for i, (side, count) in enumerate(zip((*opening, *fixed), bound, strict=True)):
            for turn in range(count):
                j = sites.index(doors[i][(side + turn) % 3])
                balance[i] -= 1
                balance[j] += 1
        assert all(b in (0, 1) for b in balance)

    def read(frame, opening, grants, funded=False):
        stock = [1] * 6 + [int(funded)] * 6 + [0] * 12
        hands = [*opening, *fixed]
        for i in grants:
            stock[i] += 1
        issued, received = Counter(), Counter()
        words = {}
        for key, sequence in frame.items():
            i = int(key)
            assert 0 <= i < 24
            words[i] = deque(bytes.fromhex(sequence))
            for b in words[i]:
                if b < 3:
                    assert b == hands[i] and stock[i] >= 2
                    hands[i] = (b + 1) % 3
                    stock[i] -= 1
                    issued[sites[i], doors[i][b]] += 1
                else:
                    assert 3 <= b < 6
                    stock[i] += 1
                    received[payers[i][b - 3], sites[i]] += 1
        assert issued == received and all(n in (0, 1) for n in stock)
        # Consume one agreed contact at a time, respecting both local orders.
        # Independent ready contacts may be consumed in either order.
        for _ in range(issued.total()):
            for i, word in words.items():
                if word and word[0] < 3:
                    j = sites.index(doors[i][word[0]])
                    partner = words[j]
                    if partner and partner[0] == 3 + payers[j].index(sites[i]):
                        word.popleft()
                        partner.popleft()
                        break
            else:
                raise ValueError("Local pages have no jointly admissible next contact")
        assert not any(words.values())
        assert stock[:6] == [1] * 6
        return stock, hands

    def verify_tasks(tasks, stock, hands):
        assert len(tasks) == 18
        for i, attempts in enumerate(tasks, 6):
            assert len(attempts) == 3 - stock[i]
            assert all(a == {"status": 8, "books": {}} for a in attempts[:-1])
            side = hands[i]
            v = doors[i][side]
            observer = sites[i]
            receipt = 3 + payers[sites.index(v)].index(observer)
            assert attempts[-1] == {
                "status": 0,
                "books": {str(observer): f"{side:02x}", str(v): f"{receipt:02x}"},
            }

    verify_tasks(data["blank"], [1] * 6 + [0] * 18, [0] * 6 + fixed)
    singles, counts = {}, [Counter() for _ in range(6)]
    assert len(data["singles"]) == len(data["pairs"]) == len(OPENINGS)
    for opening, panel in zip(OPENINGS, data["singles"], strict=True):
        assert len(panel) == 6
        verify_bound(
            opening
        )  # One at every source bounds every distinct-source subset.
        for src, frame in enumerate(panel):
            verify_bound(opening, src)
            stock, hands = read(frame, opening, (src,))
            assert sum(stock[6:12]) == 1 and sum(stock[12:]) == 0
            exit_index = stock[6:12].index(1)
            singles[opening, src] = exit_index, tuple(hands[:6])
            counts[src][exit_index] += 1

    spills, rewound = Counter(), Counter()
    measured_prices = set()
    for n, (opening, panel) in enumerate(zip(OPENINGS, data["pairs"], strict=True)):
        for k, (pair, frame) in enumerate(zip(PAIRS, panel, strict=True)):
            stock, hands = read(frame, opening, pair)
            first, second = pair
            a, next_doors = singles[opening, first]
            b, _ = singles[next_doors, second]
            # Compare both orderings by the resulting unlabelled deposits.
            c, reverse_doors = singles[opening, second]
            d, _ = singles[reverse_doors, first]
            assert sorted((a, b)) == sorted((c, d))
            expected = [int(i in (a, b)) for i in range(6)] + [
                int(a == b and i == 2 * a) for i in range(12)
            ]
            assert stock[6:] == expected and sum(expected) == 2
            spills[pair] += int(a == b)
            rewound[pair] += int(a == c)
            if a == b:
                assert (
                    first == second == a
                    and doors[first][opening[first]] == sites[6 + a]
                )
            if n in CHECKS and first == 0:
                key = f"{n}/{k}"
                verify_tasks(data["prices"][key], stock, hands)
                measured_prices.add(key)
    assert set(data["prices"]) == measured_prices
    assert set(data["funded"]) == set(map(str, CHECKS))
    for n in CHECKS:
        assert len(data["funded"][str(n)]) == 6
        for src, frame in enumerate(data["funded"][str(n)]):
            stock, _ = read(frame, OPENINGS[n], (src,), funded=True)
            exit_index = singles[OPENINGS[n], src][0]
            assert stock[6:12] == [1] * 6
            assert stock[12:] == [int(i == 2 * exit_index) for i in range(12)]

    held = load("held_books.json.gz")
    batches = [g for k in range(3, 7) for g in combinations(range(6), k)]
    assert set(held) == set(map(str, CHECKS))
    for n in CHECKS:
        for batch, frame in zip(batches, held[str(n)], strict=True):
            stock, _ = read(frame, OPENINGS[n], batch)
            assert sum(stock[6:12]) == len(batch) and not any(stock[12:])
            assert all(
                sum(b < 3 for b in bytes.fromhex(frame.get(str(i), ""))) <= 3
                for i in range(6)
            )

    independent = {
        (s, t): Fraction(sum(counts[s][i] * counts[t][i] for i in range(6)), 729**2)
        for s, t in PAIRS
    }
    return spills, rewound, independent


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the record audit.")
    spills, rewound, independent = audit()
    for pair in PAIRS:
        print(
            pair,
            spills[pair],
            "of 729 | rewound",
            rewound[pair],
            "of 729 | independent",
            independent[pair],
        )
