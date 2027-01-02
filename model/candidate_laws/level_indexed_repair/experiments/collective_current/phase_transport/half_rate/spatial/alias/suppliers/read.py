"""Verify the joint price against the free records and each signed bid."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "independent_time/books.json.gz"
FILE = HERE / "bids.json.gz"
EXTRA = HERE / "extension.json.gz"
U = 65180
S, T, A, B = WORKERS = (65163, 65155, 65252, 65176)
SUPPLIERS = (S, S, T, T)
BUYERS = (A, A, A, B, B, B)
ORDERS = (SUPPLIERS + BUYERS, (S, S, S, T, T, T) + BUYERS, BUYERS + SUPPLIERS)


EXTENDED = ORDERS[0] + (A, B)


def load():
    assert (
        sha256((HERE / "EXTEND.md").read_bytes()).hexdigest()
        == "24cb75e42f0e6e0e0db788a3bd1ff435c858ece6698f469668bd75f1d0e1dd88"
    )
    assert (
        sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
        == "7e6b543dfc922f3cfccf8a1052803e20d3caa608f614db0ca6de3a9d8afe5bf8"
    )
    raw = decompress(SOURCE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "b3784a219ec5d289242a8d5f5db5165a320ba6ec05efb08562033a257c8adc1a"
    )
    return json.loads(raw)


def stopped(chart, words, initial, k, label):
    """Recover all four budgets and doors from the checked free prefixes."""
    assert chart[U][1][2] == 65157
    primary = [x for x in words[U] if x % 8 == 5]
    assert len(primary) == k and words[U][-1] % 8 == 5
    for w, page in words.items():
        assert all(0 <= x < 6 for x in page)
        for door, v in enumerate(chart[w][0]):
            if v in words:
                slot = 3 + chart[v][1].index(w)
                assert page.count(door) == words[v].count(slot)
    assert initial == [[1, 2], [1, 0]] + [
        [2 - (c == "o"), d + (c == "o")] for c, d in zip(label[:2], (1, 0), strict=True)
    ]
    state = {}
    for w, (opening, hand) in zip(WORKERS, initial, strict=True):
        n = opening - 1
        for x in words[w]:
            if x < 3:
                assert x == hand and n > 0
                n -= 1
                hand = (hand + 1) % 3
            else:
                n += 1
        state[w] = (n, hand)
    bits = tuple(int(c == ("o" if k % 2 else "f")) for c in label)
    left, centre, right = bits
    assert state == {
        S: (0, centre),
        T: (0, 1 + right),
        A: (3 - left, 2),
        B: (3 - centre, 1),
    }
    return state, bits


def bill(chart, words, state, order, sample):
    """Reconstruct each refusal, retry, paired entry and minimal grant count."""
    bids, edits = sample
    local = state.copy()
    fresh = defaultdict(bytes)
    for w, code in zip(order, bids, strict=True):
        n, d = local[w]
        assert code == (8 if n == 0 else 0)
        n += int(code == 8)
        v = chart[w][0][d]
        slot = 3 + chart[v][1].index(w)
        assert (words[w] + fresh[w]).count(d) == (words[v] + fresh[v]).count(slot)
        fresh[w] += bytes([d])
        fresh[v] += bytes([slot])
        local[w] = (n - 1, (d + 1) % 3)
        if v in local:
            m, h = local[v]
            local[v] = (m + 1, h)
    assert edits == {str(w): page.hex() for w, page in fresh.items()}
    return bids.count(8)


def check():
    archive = load()
    raw = decompress(FILE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "9fd5176dbb0bd3863571e6cd7a2c9786d95407090307391dce1ba027debff7ad"
    )
    keys, rows = json.loads(raw)
    extra = decompress(EXTRA.read_bytes())
    assert (
        sha256(extra).hexdigest()
        == "0ffd8f1dd434793803edf73b1dddefe4bb61becf6c80c235fa06205a5e3b23b0"
    )
    extra_rows = iter(json.loads(extra))
    extended_counts = Counter()
    chart = run_path(str(SOURCE.with_name("paths.py")))["layout"](202)[3]
    assert keys == sorted(chart)
    assert [r[:2] for r in rows] == [
        [s, "".join(v)] for s in (0, 1) for v in product("fo", repeat=3)
    ]
    totals = [Counter() for _ in ORDERS]
    for scan, label, initial, marks in rows:
        _, pages, _ = archive[f"202/{scan}"][label]
        assert set(pages) == set(map(str, keys))
        before = [0] * len(keys)
        bills = []
        for k, (lengths, tests) in zip(range(1, 7), marks, strict=True):
            words = {}
            for w, i, j in zip(keys, before, lengths, strict=True):
                page = bytes.fromhex(pages[str(w)])
                assert i <= j <= len(page)
                words[w] = page[:j]
            assert (
                pages[str(U)]
                and bytes.fromhex(pages[str(U)])[lengths[keys.index(U)]] < 3
            )
            before = lengths
            state, (x, y, z) = stopped(chart, words, initial, k, label)
            prices = tuple(
                bill(chart, words, state, order, trial)
                for order, trial in zip(ORDERS, tests, strict=True)
            )
            assert prices == (4 + x * (1 - y) + y * (1 - z), 6, 2 + x + y)
            extension = next(extra_rows)
            assert extension[0][:10] == tests[0][0]
            assert all(
                extension[1][w].startswith(page) for w, page in tests[0][1].items()
            )
            value = bill(chart, words, state, EXTENDED, extension)
            assert value == 6 + x - z
            extended_counts[value] += 1
            bills.append(prices[0])
            for value, count in zip(prices, totals, strict=True):
                count[value] += 1
        edges = sum(a != b for a, b in zip(label, label[1:]))
        assert all(a + b == 8 + edges for a, b in zip(bills, bills[1:]))
        if not scan:
            print(label, bills)
    assert totals == [{4: 48, 5: 48}, {6: 96}, {2: 24, 3: 48, 4: 24}]
    assert next(extra_rows, None) is None and extended_counts == {5: 24, 6: 48, 7: 24}
    print("Price histograms in plan order", totals)
    print("After a fourth job at each buyer", extended_counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
