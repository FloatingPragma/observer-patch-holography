"""Check four changes in relative clock slope directly on matched payment paths."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "full_clock.py"))
F, U = C["F"], C["U"]
NEAR = ((229, 206), (242, 221), (292, 278), (305, 293))
FAR = ((310, 299), (320, 311), (370, 368), (380, 380))
MIDDLE = ((382, 383), (401, 405), (409, 413), (428, 435))
LATE = ((593, 624), (595, 626), (632, 669), (634, 671))
LAST = ((704, 753), (772, 831), (775, 834), (843, 912))
OTHER = ((753, 809), (775, 834), (821, 887), (843, 912))


def load(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def sources():
    base = load("books.json.gz", U["R"]["DIGEST"])
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    prefixes = load(
        "gateway_prefix.json.gz",
        "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9",
    )
    eighty = load(
        "eighty.json.gz",
        "a413ad64a1b5a2b51dfdd6d34d2d0a4c337012e5f9a562a1d006a4212bf43508",
    )
    continuation = load(
        "curvature.json.gz",
        "e5fcfcbd1afb8c66adb078ef728ab7d75ad8ed70cd163a007a8b3fc6c14517b3",
    )
    assert len(prior) == 3 and prior.keys() == continuation.keys() == prefixes.keys()
    tails = load(
        "memory_tail.json.gz",
        "262cc13941fcd5e955a50ef83a265503fc30b8af97881b09239c866a16292e9f",
    )
    total = 0
    for label, panel in prior.items():
        long = label == F["LONG"]
        shots = list(trains[label]["train"]["shots"])
        assert len(shots) == 128
        if long:
            shots.extend(eighty)
        extra = continuation[label]
        total += len(extra["shots"])
        shots.extend(extra["shots"])
        assert len(shots) == 592 and len(tails[label]["shots"]) == 12
        shots.extend(tails[label]["shots"])
        for k, (opening, neighbours) in (extra["more"] | tails[label]["more"]).items():
            assert k not in panel["roster"] and k not in panel["opening"]
            panel["roster"][k] = neighbours
            panel["opening"][k] = opening

        # Predict with only the opening and the two emitters. Then check every
        # observed route, including the service that precedes each local reading.
        row = base[label]["21-33-1"]
        prediction = U["trace"](row, panel, None, 302)
        assert U["trace"](row, panel, shots, 302) == prediction
        roster = {int(k): v for k, v in panel["roster"].items()}
        books = C["joined"](prefixes[label], [s["books"] for s in shots])
        gaps, _, counts = C["past"](books, roster, panel["sink"])
        assert all(gaps[k] == v for _, k, v in prediction)
        # One receipt on two openings knows an earlier path even before
        # both readers have received a new payment in the train.
        prefix = C["joined"](prefixes[label], [])
        before = C["past"](prefix, roster, panel["sink"])[0]
        pairs = {k: 0 for k in before}
        pairs.update({k: n for n, k, _ in prediction})
        if not long:
            assert gaps.keys() - pairs.keys() == {(-1, 95, 53)}
            first = C["joined"](prefixes[label], [s["books"] for s in shots[:2]])
            assert (-1, 95, 53) in C["past"](first, roster, panel["sink"])[0]
            pairs[-1, 95, 53] = 1
        assert pairs.keys() == gaps.keys() and len(gaps) == 1789
        yield label, long, books, counts, pairs
    assert total == 1360


def windows(long):
    return (
        (-1, FAR if long else NEAR, (94, 99, 118, 123) if long else (60, 66, 88, 93)),
        (1, MIDDLE, (124, 131, 133, 140)),
        (-1, LATE, (204, 204, 219, 219)),
        (
            1,
            OTHER if long else LAST,
            (263, 270, 287, 296) if long else (245, 270, 270, 296),
        ),
    )


def check_windows(long, pairs, counts):
    # A positive sign means X precedes Y. The outer signs alternate.
    left = (1, 309, 299) if long else (1, 228, 206)
    assert pairs[left] == (94 if long else 60)
    assert pairs[-1, 429, 436] == 142
    assert pairs[-1, 844, 913] == 296
    previous = 0
    for s, group, when in windows(long):
        keys = [(t, i, j) for t, (i, j) in zip((s, -s, -s, s), group, strict=True)]
        assert tuple(pairs[k] for k in keys) == when
        assert previous < group[0][1]
        previous = group[-1][1]
        for col, h in enumerate((7, 18)):
            ids = [r[col] for r in group]
            assert ids == sorted(set(ids))
            a, b, c, d = [counts[h][i] for i in ids]
            assert all(v - u == z - w for u, v, w, z in zip(a, b, c, d, strict=True))


def word(h, book, i, length):
    return str(h) + "." + "".join(map(str, book[max(0, i - length + 1) : i + 1]))


def ticks(books, table, length):
    offset, prices = table
    assert min(prices.values()) > 0
    values = {}
    for h in (7, 18):
        book = books[h]
        t = 0 if h == 7 else offset
        readings = [t]
        for i, symbol in enumerate(book):
            t += prices.get(word(h, book, i, length), 11)
            if symbol >= 3:
                readings.append(t)
        values[h] = readings
    return values


def check_costs(pairs, values, limit, margin, failure=None):
    def gap(k):
        s, i, j = k
        return s * (values[18][j] - values[7][i])

    assert min(gap(k) for k, n in pairs.items() if n <= limit) >= margin
    if failure:
        n, i, j, delta = failure
        assert pairs[1, i, j] == n and gap((1, i, j)) == delta < 0
        assert min(gap(k) for k, m in pairs.items() if m < n) > 0


def exclude_one_previous(pairs, books, counts, terms):
    # Sum the required gaps symbolically. The offset cancels.
    assert len(terms) == 21 and sum(n * s for n, s, _, _ in terms) == 0
    weights = Counter()
    for n, s, i, j in terms:
        assert n > 0 and pairs[s, i, j] <= 290
        for h, r, sign in ((7, i, -s), (18, j, s)):
            for k in range(sum(counts[h][r])):
                weights[word(h, books[h], k, 2)] += sign * n
    assert {k: v for k, v in weights.items() if v} == {
        "18.14": -649707,
        "18.51": -649707,
        "7.03": -2771650,
        "7.30": -2771650,
    }


def check_separate(books, pairs, long):
    # Independent optical rates with a one-entry memory. For q=exp(1/H)
    # and n>=0 bracket q**n by (1+1/H)**n and (H/(H-1))**n.
    # For negative n invert and swap. Round outwards at each multiplication.
    scale, h, endpoint = 10**24, 55_000_000, 3_996_000_000

    def power(n, upper):
        a, b = (h, h - 1) if upper == (n >= 0) else (h + 1, h)
        if n < 0:
            a, b = b, a
        factor = (scale * a + (b - 1) * upper) // b
        out = scale
        extra = (scale - 1) * upper
        k = abs(n)
        while k:
            if k % 2:
                out = (out * factor + extra) // scale
            factor = (factor * factor + extra) // scale
            k //= 2
        return out

    choices = json.loads((HERE / "separate.json").read_text())
    table = choices["B" if long else "A"]
    assert all(
        word(h, w, i, 2) in table[1]
        for h in (7, 18)
        for w in (books[h],)
        for i in range(len(w))
    )
    values = ticks(books, table, 2)
    target = (1, 850, 920) if long else (-1, 852, 922)
    misses = 0
    for (s, i, j), n in pairs.items():
        x, y = values[7][i], values[18][j]
        if n <= 296:
            misses += s * (y - x) <= 0
        if n <= 297:
            lo = s * (power(y - x, s < 0) + power(y - endpoint, s < 0) - scale)
            assert lo > 0 and (n > 296 or lo * 20000 > scale)
        if (s, i, j) == target:
            hi = s * (power(y - x, s > 0) + power(y - endpoint, s > 0) - scale)
            assert hi < 0
    assert pairs[target] == 298 and misses == (0 if long else 5)


def main():
    raw = (HERE / "memory.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "4e07b94f12487142c0302b82b531705f5cee8db6c6b1c00352f38780d7565db0"
    )
    tables = json.loads(raw)
    replacement = json.loads((HERE / "replacement.json").read_text())
    for label, long, books, counts, pairs in sources():
        check_windows(long, pairs, counts)
        check_separate(books, pairs, long)
        if long:
            check_costs(
                pairs, ticks(books, tables["other"], 2), 296, 5, (298, 850, 920, -602)
            )
            failure = (298, 850, 920, -73)
        else:
            check_costs(
                pairs, ticks(books, tables["two"], 2), 289, 8, (290, 828, 894, -1450)
            )
            exclude_one_previous(pairs, books, counts, tables["terms"])
            failure = (302, 861, 933, -106)
        check_costs(pairs, ticks(books, tables["all"], 3), 296, 4, failure)
        check_costs(pairs, ticks(books, replacement, 3), 302, 10)
        print(
            label, "four windows, first frozen two-previous failure at pair", failure[0]
        )
    print("1396 additional releases. Replacement positive on all 5367 comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
