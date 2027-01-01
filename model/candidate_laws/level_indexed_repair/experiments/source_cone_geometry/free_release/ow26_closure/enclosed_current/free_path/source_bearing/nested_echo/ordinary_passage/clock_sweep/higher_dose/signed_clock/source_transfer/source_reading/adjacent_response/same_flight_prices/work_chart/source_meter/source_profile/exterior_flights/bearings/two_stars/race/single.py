"""Can one grant change the order inferred by 7 and 18 at the same receipt numbers?"""

from runpy import run_path
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE / "curvature.py"))
C, F = Z["C"], Z["F"]


def grants():
    label = F["LONG"]
    panel = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])[label]
    prefix = Z["load"](
        "gateway_prefix.json.gz",
        "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9",
    )[label]
    trials = Z["load"](
        "single.json.gz",
        "4888fcc08c4c15bccf663b687650ada6dff8acfe01835518340e5cbe57e85250",
    )
    roster = {int(k): v for k, v in panel["roster"].items()}
    assert roster[7][0][:2] == [0, 16] and roster[7][1][:2] == [0, 16]
    assert roster[18][1][2] == 35
    for root in (0, 16):
        shot = trials[str(root)]
        u = panel["opening"][str(root)]
        assert shot["grant"] == [root, u[2] + u[3], 1]
        path = F["R"]["route"](root, shot["books"], roster, panel["sink"])[0]
        books = C["joined"](prefix, [shot["books"]])
        gaps, _, counts = C["past"](books, roster, panel["sink"])
        yield root, books, counts, gaps, path


def table(name):
    return json.loads((HERE / name).read_text())


def separate(books, long, pairs, wrong=None):
    other = run_path(str(HERE / "separate.py"))
    values = other["priced"](books, other["replacement"](long))
    for key in pairs:
        if key == wrong:
            assert other["bound"](values, other["NEW"], key, upper=True) < 0
        else:
            assert other["bound"](values, other["NEW"], key) * 10000 > other["SCALE"]
    if wrong:
        assert wrong in pairs


def common(books, pairs, prices, length, wrong=None):
    v = Z["ticks"](books, prices, length)
    failures = {(s, i, j) for s, i, j in pairs if s * (v[18][j] - v[7][i]) <= 0}
    assert failures == ({wrong} if wrong else set())
    return v[7][98], v[18][56]


def check_memory(panels, trials):
    # One price per current symbol cannot fit the first two preparations
    # with the same increasing conversions. The extra issue only increases X.
    for label, long, _, counts, pairs in panels:
        assert counts[7][292] == (108, 91, 93, 126 + int(not long), 126, 126)
        assert counts[18][278] == (126, 71, 81, 93, 92, 93)
        key = (-1 if long else 1, 292, 278)
        assert pairs[key] == (87 if long else 88)

    # For each receipt j, take the latest permitted integer below the first
    # upper bound from any uninterrupted experiment, then add j/1000.
    prices = {
        "04": 2,
        "05": 6,
        "15": 3,
        "23": 3,
        "24": 2,
        "25": 6,
        "31": 2,
        "42": 2,
        "50": 2,
        "52": 6,
    }

    def index(book):
        prefix = ""
        t = 0
        values = [0]
        for op in book:
            prefix = prefix[-1:] + str(op)
            t += prices.get(prefix, 1)
            if op >= 3:
                values.append(t)
        return values

    rows = [(index(books[7]), pairs) for _, _, books, _, pairs in panels]
    ceiling = max(x[-1] for x, _ in rows) + 1
    upper = [ceiling] * 934
    for x, pairs in rows:
        for s, i, j in pairs:
            if s < 0:
                upper[j] = min(upper[j], x[i])
    for j in range(932, 0, -1):
        upper[j] = min(upper[j], upper[j + 1])
    y = [1000 * (u - 1) + j for j, u in enumerate(upper)]
    assert all(y[j] < y[j + 1] for j in range(1, 933))

    for donor, books, _, gaps, _ in trials:
        x = index(books[7])
        assert x[98] == (347 if donor == 0 else 348)
        rows.append((x, gaps))
    assert y[56] == 347056
    for x, pairs in rows:
        assert min(s * (y[j] - 1000 * x[i]) for s, i, j in pairs) > 0
    print("One shared rule. 347 < 347.056 < 348.")


def check_variation(panels, trials):
    # Work in 7's additive units. At 18 all openings share one increasing
    # table Y[j] indexed by the receipt number, regardless of the sender.
    from collections import Counter

    witness = table("variation.json")
    source = {
        label: (books, counts, pairs) for label, _, books, counts, pairs in panels
    }
    coef = Counter()
    dates = Counter()
    assert len(witness["terms"]) == 28
    for n, label, s, i, j in witness["terms"]:
        books, counts, pairs = source[label]
        assert n > 0 and (s, i, j) in pairs
        dates[j] += n * s
        for k in range(sum(counts[7][i])):
            coef[Z["word"](7, books[7], k, 2)] -= n * s
    assert sum(dates.values()) == 0
    assert all(v <= 0 for v in coef.values())
    weights = [sum(v for k, v in dates.items() if k > j) for j in range(1, 933)]
    assert sum(max(v, 0) for v in weights) == 3643
    assert sum(min(v, 0) for v in weights) == -8140

    # Attain both extremal steps with weak inequalities. Adding any
    # positive multiple of the strict fit above gives strict inequalities.
    prices = witness["prices"]
    assert min(prices.values()) >= 0

    def index(book):
        total = 0
        x = [0]
        for k, op in enumerate(book):
            total += prices.get(Z["word"](7, book, k, 2), 0)
            if op >= 3:
                x.append(total)
        return x

    domains = [(index(b[7]), pairs) for _, _, b, _, pairs in panels]
    domains.extend((index(b[7]), gaps) for _, b, _, gaps, _ in trials)
    y = [0] * 934
    for x, pairs in domains:
        for s, i, j in pairs:
            if s > 0:
                y[j] = max(y[j], x[i])
    for j in range(2, 934):
        y[j] = max(y[j], y[j - 1] + 3643)
    for j in range(932, 0, -1):
        y[j] = max(y[j], y[j + 1] - 8140)
    steps = [y[j + 1] - y[j] for j in range(1, 933)]
    assert (min(steps), max(steps)) == (3643, 8140)
    for x, pairs in domains:
        assert all(s * (y[j] - x[i]) >= 0 for s, i, j in pairs)
    print("Sharp infimum for the ratio of receipt gaps at 18 is 8140/3643.")


def main():
    old = table("replacement.json")
    both = table("combined.json")
    short = table("one_back.json")
    panels = list(Z["sources"]())
    trials = list(grants())
    check_memory(panels, trials)
    check_variation(panels, trials)
    for _, long, books, _, pairs in panels:
        separate(books, long, pairs)
        common(books, pairs, both, 3)
        if long:
            common(books, pairs, short, 2)

    # The arrows follow from the actual tickets. Only the calibration can
    # identify the dates assigned to identical prefixes across preparations.
    histories = {}
    for root, books, counts, gaps, path in trials:
        at7, at18 = sum(counts[7][98]), sum(counts[18][56])
        assert (at7, at18) == (195, 112)
        assert books[7][193] == 0
        assert books[7][194] == (3 if root == 0 else 4) and books[18][111] == 5
        histories[root] = bytes(books[7][:194]), bytes(books[18][:112])
        target = (1 if root == 0 else -1, 98, 56)
        assert target in gaps and (-target[0], 98, 56) not in gaps
        if root == 0:
            assert path[3:25] == [
                7,
                16,
                29,
                16,
                33,
                52,
                35,
                56,
                83,
                56,
                37,
                58,
                87,
                60,
                87,
                58,
                37,
                20,
                37,
                56,
                35,
                18,
            ]
        else:
            assert path[20:26] == [18, 35, 52, 33, 16, 7]
        x, y = common(books, gaps, old, 3, target if root == 0 else None)
        assert (x, y) == ((32619, 32556) if root == 0 else (32887, 32556))
        separate(books, True, gaps, target if root == 16 else None)
        wide = common(books, gaps, both, 3)
        narrow = common(books, gaps, short, 2)
        assert wide == ((32486, 32501) if root == 0 else (32745, 32501))
        assert narrow == ((521970, 525353) if root == 0 else (525378, 525353))
        print(
            "Grant at", root, "order", target, "indices after refitting", wide, narrow
        )
    assert histories[0] == histories[16]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
