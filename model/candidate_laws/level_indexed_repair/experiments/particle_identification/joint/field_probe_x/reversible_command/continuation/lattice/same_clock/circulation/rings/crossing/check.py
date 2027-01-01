"""Date the same loop currents by crossings and by outside payments."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

RINGS = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
BOOKS = RINGS["BOOKS"]
GAPS = (1, 3, 7)


def dates(sites):
    """Map each local word prefix to a receipt count and a last matched issue."""
    clocks, arrivals, previous = {}, {}, {}
    words = {
        u: np.frombuffer(bytes.fromhex(raw), dtype=np.uint8) & 7
        for u, (_, _, raw) in sites.items()
    }
    for u, (near, _, _) in sites.items():
        clocks[u] = np.r_[0, (words[u] >= 3).cumsum()]
        for door, r in enumerate(near):
            if r < 0:
                continue
            receipts = np.flatnonzero(words[r] == 3 + sites[r][1].index(u)) + 1
            issues = np.flatnonzero(words[u] == door) + 1
            assert len(receipts) == len(issues)
            arrivals[r, u] = receipts
            latest = np.zeros(len(words[r]) + 1, dtype=np.int64)
            latest[receipts] = issues
            previous[r, u] = np.maximum.accumulate(latest)
    return clocks, arrivals, previous


def marks(sites, timing, x, y, r, payer):
    clocks, arrivals, previous = timing
    yield "shared", clocks[r][arrivals[r, payer]]
    others = set(sites[r][0]) - {payer}
    assert len(others) == 2 and others <= set(x + y)
    for u in sorted(others):
        assert (u in x) != (u in y)
        yield "other", clocks[r][arrivals[r, u]]
        external = set(sites[u][0]) - set(x + y) - {-1}
        assert len(external) <= 1
        for w in external:
            # At each W to U receipt look back to R's last issue to U.
            yield "outside", clocks[r][previous[u, r][arrivals[u, w]]]


def add(total, matrix, seq, q):
    total["streams"] += 1
    total["undated"] += int(np.count_nonzero(seq == 0))
    assert np.all(seq[1:] >= seq[:-1])
    seq = seq[seq > 0]
    gaps = np.diff(seq)
    total["constant"] += int(len(gaps) > 0 and gaps.min() == gaps.max())
    total["repeated"] += int(np.count_nonzero(gaps == 0))
    total["gaps"] += len(gaps)
    diff = np.diff(q[seq - 1])
    for lag in GAPS:
        if len(diff) <= lag:
            continue
        products = -diff[:-lag] * diff[lag:]
        equal = gaps[:-lag] > 0
        for j in range(1, lag + 1):
            equal &= gaps[:-lag] == gaps[j : j + len(products)]
        for mode, keep in enumerate((slice(None), equal)):
            samples = products[keep]
            score = int(samples.sum())
            total[lag, mode, "n"] += len(samples)
            total[lag, mode, "sum"] += score
            if lag == 3:
                total[mode, "sign", (score > 0) - (score < 0)] += 1
            if lag == 7:
                windows = np.lib.stride_tricks.sliding_window_view(diff, 8)[keep]
                left, right = windows[:, 3::-1], windows[:, 4:]
                gram = -(left.T @ right)
                matrix[mode] += gram + gram.T


def principal(m, indices):
    # Unbounded integers for the determinant.
    result = 0
    for order in permutations(indices):
        term = 1
        for i, col in enumerate(order):
            term *= int(m[indices[i], col])
            for earlier in order[:i]:
                if earlier > col:
                    term *= -1
        result += term
    return result


def witness(m):
    for size in range(1, 5):
        for indices in combinations(range(4), size):
            if principal(m, indices) < 0:
                return indices
    return None


def panel(data, seeds, fresh=False, transfer=False):
    loops, contacts = RINGS["rings"]({int(k): v for k, v in data["near"].items()})
    counts = defaultdict(Counter)
    forms = defaultdict(lambda: np.zeros((2, 4, 4), dtype=np.int64))
    for seed in seeds:
        sites = RINGS["native"](data, seed) if fresh else BOOKS["unpack"](data, seed)
        series = RINGS["currents"](sites, loops)
        timing = dates(sites)
        for (a, b), (x, y) in contacts.items():
            for payer, r in ((a, b), (b, a)):
                q = series[x, r] ** 2 + series[y, r] ** 2
                for method, seq in marks(sites, timing, x, y, r, payer):
                    key = (method, "up" if r > payer else "down")
                    add(counts[key], forms[key], seq, q)
    print("Openings", len(seeds))
    for key in sorted(counts):
        c = counts[key]
        if key[0] == "shared":
            assert c["constant"] == 0 and c["streams"] == len(seeds) * 102
            v = np.array([0, -1, 0, 2])
            scores = [int(v @ mat @ v) for mat in forms[key]]
            assert all(score < 0 and score % 2 == 0 for score in scores)
            print("shared", key[1], "mixed sums", [score // 2 for score in scores])
        if transfer:
            assert all(witness(m) is not None for m in forms[key])
            assert c["constant"] == 0
            if key[0] == "shared":
                assert [i // 2 for i in scores] == {
                    "up": [-15150, -2851],
                    "down": [-140200, -935],
                }[key[1]]
            print("new", *key, c["streams"], c["constant"])
            for mode in (0, 1):
                print(
                    mode, [c[k, mode, "sum"] for k in GAPS], witness(forms[key][mode])
                )
            if key[0] == "outside":
                assert all(c[k, 0, "sum"] > 0 for k in GAPS)
                assert witness(forms[key][0]) == (1, 3)
                v = np.array([-1, 4, 0, -2])
                value = int(v @ forms[key][0] @ v)
                assert value // 2 == {"up": -391469, "down": 1257}[key[1]]
                print("outside", key[1], "mixed sum", value // 2)
            continue
        assert c["constant"] == 0
        if key[0] == "shared":
            for mode in (0, 1):
                assert c[1, mode, "sum"] > 0 and c[3, mode, "sum"] > 0
                assert witness(forms[key][mode]) is not None
                if fresh and key[1] == "up" and mode:
                    assert c[7, mode, "sum"] == 298
                    assert forms[key][mode][1::2, 1::2].tolist() == [
                        [5134, 3099],
                        [3099, 596],
                    ]
                else:
                    assert c[7, mode, "sum"] < 0
        else:
            assert c["streams"] == len(seeds) * 204
        if key[0] == "outside":
            assert all(c[k, 0, "sum"] > 0 for k in GAPS)
            assert all(witness(m) is not None for m in forms[key])
            # One witness selected after the matrix test.
            v = np.array([-1, 4, 0, -2])
            value = int(v @ forms[key][0] @ v)
            assert value < 0 and value % 2 == 0
            print("outside", key[1], "mixed sum", value // 2)
        print(
            *key,
            *(c[t] for t in ("streams", "constant", "undated", "repeated", "gaps")),
        )
        for mode, label in enumerate(("all", "equal")):
            values = [(c[k, mode, "n"], c[k, mode, "sum"]) for k in GAPS]
            signs = tuple(c[mode, "sign", i] for i in (-1, 0, 1))
            print(label, values, signs, witness(forms[key][mode]))
    return counts, forms


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    data = BOOKS["read"]()
    panel(data, (2942, *BOOKS["TRAIN"]))
    panel(data, BOOKS["HELD"])
    if "--native" in sys.argv:
        panel(data, range(2027010100, 2027010108), True)
        panel(data, range(2027010108, 2027010116), True, transfer=True)
