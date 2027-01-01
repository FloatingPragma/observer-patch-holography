"""Read the adaptive, fixed, and changed-response copies, at both placements."""

from collections import Counter
from functools import lru_cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
BOOK = HERE / "repeat.json.gz"
CASES = tuple(product(range(3), range(3), (0, 7), ("adaptive", "fixed", "short")))
SEQUENCES = {
    "0001": "SSXX",
    "0010": "SSXX",
    "010001": "SSSSXS",
    "010010": "SSSSXS",
    "010100": "SSSSSX",
    "100010": "SSSXSS",
    "100100": "SSSXSS",
    "101000": "SSSSSX",
}


def choose(bits):
    if bits in SEQUENCES:
        return ""
    choices = {v[len(bits)] for k, v in SEQUENCES.items() if k.startswith(bits)}
    assert len(choices) == 1
    return choices.pop()


def command(arm, bits):
    if arm == "adaptive":
        return choose(bits)
    return "S" if len(bits) < (8 if arm == "fixed" else 7) else ""


DIGEST = "075c57433f65862a4cea406dc5a9e344ba30d6b885c3b1e0194893ba3dcbef77"


def model(first):
    # At S count from its X door. At X use its printed door numbers.
    positions = ((0, 2), (1, 0), (2, 0), (0, 0), (1, 1), (2, 1), (0, 1), (2, 2))
    s_out = "XcP" if first else "XPc"
    x_out = "cSc"
    bits = {}
    for z, (i, j) in enumerate(positions):
        for initial in "SX":
            p, q = i, j
            letter = initial
            while letter in "SX":
                if letter == "S":
                    letter = s_out[p]
                    p = (p + 1) % 3
                else:
                    letter = x_out[q]
                    q = (q + 1) % 3
            k = 1 if initial == "S" else 3
            assert positions[(z + k) % 8] == (p, q)
            bits[z, initial] = int(letter == "P")

    def response(z, cmd):
        ans = ""
        for c in cmd:
            ans += str(bits[z, c])
            z = (z + (1 if c == "S" else 3)) % 8
        return ans

    table = {response(z, "S" * 8): z for z in range(8)}
    assert len(table) == 8
    for i, (ans, cmd) in enumerate(SEQUENCES.items()):
        z = ([0, 3, 6, 1, 4, 7, 2, 5][i] - int(not first)) % 8
        assert response(z, cmd) == ans
        assert all(choose(ans[:n]) == c for n, c in enumerate(cmd))
        assert (cmd.count("S") + 3 * cmd.count("X")) % 8 == 0

    # All positive lengths with the property of restoring a position.
    fixed = {}
    for n in range(1, 9):
        for letters in product("SX", repeat=n):
            if (letters.count("S") + 3 * letters.count("X")) % 8:
                continue
            outcomes = {response(z, letters) for z in range(8)}
            fixed[n] = max(fixed.get(n, 0), len(outcomes))
    assert fixed == {4: 4, 6: 6, 8: 8}

    @lru_cache(None)
    def possible(group, shift, remaining, restore):
        if len(group) == 1 and (not restore or not shift):
            return True
        if remaining == 0:
            return False
        for c in "SX":
            sub = [[], []]
            for z in group:
                sub[bits[(z + shift) % 8, c]].append(z)
            k = (shift + (1 if c == "S" else 3)) % 8
            if all(possible(tuple(g), k, remaining - 1, restore) for g in sub if g):
                return True
        return False

    optimum = tuple(
        next(i for i in range(9) if possible(tuple(range(8)), 0, i, r))
        for r in (False, True)
    )
    assert optimum[1] == 6
    return response, table, optimum


def observe(panel, key, run, rows, stats):
    p, h, d, s, x, f, y = panel["sites"]
    chart = panel["chart"]
    t, words, _ = OLD["cut"](panel, key, run)
    assert tuple(sum(c < 3 for c in words[u]) % 3 for u in (s, x)) == (
        int(p == 662994),
        2,
    )
    assert 321 + t + 8 * int(key[-1]) - 3 * t >= 70
    first = p == 662994
    response, table, opt = model(first)
    assert chart[str(s)][0] == ([p, x, -1] if first else [x, p, -1])
    assert chart[str(x)][0] == [-1, s, -1]

    def code(u, v):
        return chart[str(u)][1].index(v) + 3

    def read_bits(pages):
        w = bytes.fromhex(pages[str(p)]).split(bytes([code(p, h)]))
        assert not w[-1] and all(c in (b"", bytes([code(p, s)])) for c in w)
        return "".join("1" if c else "0" for c in w[:-1])

    for (a, b, L, arm), row in zip(CASES, rows, strict=True):
        before, cmd, initial, final = row
        z = (a + 3 * b) % 8
        bits = read_bits(initial)
        held = read_bits(final)
        assert len(bits) == len(cmd) and command(arm, bits) == ""
        assert all(c == command(arm, bits[:i]) for i, c in enumerate(cmd))
        assert bits == response(z, cmd)
        assert table[held] == (z - int(arm == "short")) % 8
        if arm == "fixed":
            assert bits == held
        elif arm == "adaptive":
            assert SEQUENCES[bits] == cmd and bits.count("1") == len(cmd) // 2 - 1
        # Reconstruct the issued and received pages, including H's independent payments.
        hand = {s: int(first), x: 2, h: 0}
        stock = {s: a, x: b}
        events = {}

        def pay(u, count):
            for _ in range(count):
                i = hand[u]
                hand[u] = (i + 1) % 3
                events.setdefault(str(u), bytearray()).append(i)
                v = chart[str(u)][0][i]
                if v >= 0:
                    events.setdefault(str(v), bytearray()).append(code(v, u))
                    if v in stock:
                        stock[v] += 1

        def settle():
            for _ in range(4):
                for u in (x, s):
                    k = min(3, stock[u])
                    stock[u] -= k
                    pay(u, k)
            assert not any(stock.values())

        def same(expected):
            assert {k: v.hex() for k, v in events.items()} == expected
            events.clear()

        settle()
        for _ in range(L):
            pay(h, 3)
            settle()
        same(before)
        for word, expected in ((cmd, initial), ("S" * 8, final)):
            for c in word:
                stock[s if c == "S" else x] += 1
                settle()
                pay(h, 3)
            same(expected)
        stats[arm, len(cmd)] += 1
    return opt


def check():
    data = OLD["load"](BOOK, DIGEST)
    panels = OLD["load"](OLD["TURN"] / "books.json.gz", OLD["ORIGINAL"])
    runs = {(p["sites"][0], k): (p, r) for p in panels for k, r in p["runs"].items()}
    stats = Counter()
    opt = {}
    for p, k, rows in data:
        panel, run = runs.pop((p, k))
        opt[p] = observe(panel, k, run, rows, stats)
    assert not runs and len(data) == 32 and sum(stats.values()) == 1728
    print("Minimum adaptive budgets for identification alone and with return", opt)
    print("Trials", sorted(stats.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
