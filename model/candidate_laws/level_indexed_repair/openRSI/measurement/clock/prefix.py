"""Check the mounted prefixes from the direct Z books. No settlement simulation."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from math import prod
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).with_name("separate.py")))
D = S["D"]
ARMS = "ABC"
SLOTS = "B0 A0 C1 B0 B1 C0 A1 B1".split()
WORDS = ("BABC", "BBCA", "ABCB", "BCAB", "BACB", "BCBA", "ACBB", "CBAB")
THREE = "C0 A0 B1 A1 B0 C1".split()
ENROLLED = (1, 2, 5, 6, 7)


def paths(base):
    root = base["root"]
    routes = []
    for cell in base["cells"]:
        route = [cell["v"], cell["y"]]
        while route[-1] != root:
            route.append(base["parent"][str(route[-1])])
        routes.append(route)
    senders = [i for route in routes for i in route[:-1]]
    assert len(set(senders)) == len(senders)
    assert [p[-2] for p in routes] == base["chart"][str(root)][0]
    return routes


def prefix(base, record, routes, enabled, slots):
    # Follow only the part of mounted that determines J's payment word.
    # Stock is a lower bound. Omitted credits from side payments only help.
    j = base["root"]
    chart = base["chart"]
    stock, hand, grants = Counter(), {}, Counter()
    bits = {}
    for label, route, cell in zip(ARMS, routes, base["cells"], strict=True):
        v = route[0]
        x, y = S["signs"](record[str(v)])
        bits[label] = int(x != y) if enabled else 0
        for i, k in pairwise(route):
            doors = chart[str(i)][0]
            assert k in doors and len(set(doors)) == 3
            assert i in chart[str(k)][1]
            assert (j in doors) == (k == j)
            initial = cell["u"] if i == v else k
            hand[i] = doors.index(initial)
            stock[i] = int(i != v)
            mask = 5 if i == v else 0
            for op in bytes.fromhex(record[str(i)]):
                if op % 8 < 3:
                    assert stock[i] > 1 and op % 8 == hand[i]
                    hand[i] = (hand[i] + 1) % 3
                    stock[i] -= 1
                else:
                    stock[i] += 1
                    mask |= op // 8
            assert stock[i] == 1 and (mask == 7 if i == v else mask <= 7)
    word = bytearray.fromhex(record[str(j)])
    prefix = len(word)
    issues = 0
    for label, b in slots:
        if bits[label] != int(b):
            continue
        route = routes[ARMS.index(label)]
        for step, (i, k) in enumerate(pairwise(route)):
            doors = chart[str(i)][0]
            n = (doors.index(k) - hand[i]) % 3 + 1
            amount = n - int(step > 0)
            grants[i] += amount
            stock[i] += amount
            for t in range(n):
                assert stock[i] > 1
                stock[i] -= 1
                issues += 1
                out = doors[hand[i]]
                hand[i] = (hand[i] + 1) % 3
                if t + 1 < n:
                    assert out not in (j, k)
                    continue
                assert out == k
                stock[k] += 1
                if k == j:
                    word.append(8 * 7 + 3 + chart[str(j)][1].index(i))
    targets = [chart[str(j)][1][op % 8 - 3] for op in word[prefix:]]
    return "".join(ARMS[chart[str(j)][0].index(i)] for i in targets), grants, issues


def panel(base, late, device):
    rows = D["read"](base, late)
    routes = paths(base)
    visible = {str(i) for route in routes for i in route[1:]}
    common = {}
    census, reduced = {}, {}
    bills = {}
    for name, (answers, _) in rows.items():
        record = base["records"][name + "0"]
        initial = tuple(record[i] for i in sorted(visible))
        word = record[str(base["root"])]
        assert common.setdefault(word, initial) == initial
        for route in routes:
            payments = bytes.fromhex(record[str(route[0])])
            assert len(payments) == 3 and payments[-1] % 8 < 3
        z = prod(answers[0])
        for enabled in (True, False):
            letters, grants, issues = prefix(base, record, routes, enabled, SLOTS)
            assert bills.setdefault("fixed", (grants, issues)) == (grants, issues)
            short, small, length = prefix(base, record, routes, enabled, THREE)
            assert bills.setdefault("small", (small, length)) == (small, length)
            if not enabled:
                assert short == "CAB"
                assert letters == WORDS[0]
                continue
            split = next(k for k, word in enumerate(WORDS) if word[:3] == letters[:3])
            assert WORDS[split] == letters
            _, actual, _, _ = S["read"](base, name, answers)
            assert split == sum(x << i for i, x in enumerate(actual))
            for setting, ans in enumerate(answers):
                assert prod(ans) == z * (-1) ** ((split & setting).bit_count())
            if split in ENROLLED:
                expected = {1: "CAB", 2: "CAB", 5: "ABC", 6: "ABC", 7: "BAC"}[split]
                assert short == expected
                m, n = {"C": (z, -z), "A": (-z, z), "B": (-z, -z)}[short[0]]
                assert (m, n) == (prod(answers[4]), prod(answers[7]))
                reduced[name] = (record[str(base["root"])], short[0])
                assert (letters[0] == "C") == (split == 7)
                assert [k for k in ENROLLED if WORDS[k][:2] == letters[:2]] == [split]
            census[name] = (record[str(base["root"])], letters, split)
    assert len(common) == 8
    grants, issues = bills["fixed"]
    assert (grants.total(), issues) == ((40, 76) if base["mount"][0] == 4 else (32, 60))
    small, length = bills["small"]
    assert (small.total(), length) == ((21, 49) if base["mount"][0] == 4 else (21, 45))
    print(base["mount"], "grants, issues", grants.total(), issues)
    for turn in (0, 1):
        axes = (0, 1, 2) if turn else (0, 4, 7)
        pools, brief = [], []
        for axis in axes:
            keys = [
                f"{v}{x}{turn}"
                for s in (True, False)
                for v, x in device["enroll"](axis, s)
            ]
            assert {census[k][2] for k in keys} == set(ENROLLED)
            brief.append(Counter(reduced[k] for k in keys))
            pools.append(
                [
                    Counter((census[k][0], census[k][1][:n]) for k in keys)
                    for n in range(4)
                ]
            )
        for i, k in combinations(range(3), 2):
            assert D["tv"](brief[i], brief[k]) / 64 == F(1, 4)
            assert [
                D["tv"](a, b) / 64 for a, b in zip(pools[i], pools[k], strict=True)
            ] == [0, F(i == 0, 4), F(1, 4), F(1, 4)]


def main():
    path = D["SOURCE"] / "device.py"
    assert sha256(path.read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    device = run_path(str(path))
    bases = D["archive"](D["SOURCE"], D["SOURCE_DIGEST"])
    late = D["archive"](D["SOURCE"] / "after", D["AFTER_DIGEST"])
    assert [b["mount"] for b in bases] == [[4, 1], [5, 1], [6, -1]]
    assert len({word[:3] for word in WORDS}) == 8
    for base, after in zip(bases, late, strict=True):
        panel(base, after, device)
    print("384 prefixes. All 2688 other products. Three pairs on both gate orders.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
