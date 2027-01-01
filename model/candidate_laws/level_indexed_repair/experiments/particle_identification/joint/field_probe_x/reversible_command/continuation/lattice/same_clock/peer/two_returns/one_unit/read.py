"""Read H's anonymous receipts, then test P's purchase and named payments."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "mixer" / "read.py"))
TAGS = tuple(a + b for a in "FVYW" for b in "SX")
QUESTIONS = (31, 34, 37, 39, 42, 52, 55, 62, 65, 67)
HASHES = {
    "answers": "641c631fb74690091e65e632c7df29b1ae247f0a1a61b260d55c4354d2731097",
    "priced": "204a21a33f0e903137dd3d0d0b92cea59dfa109457b04441890f6bbfed4127db",
}


def archive(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    return json.loads(raw)


def groups(run, h, n):
    parts = bytes.fromhex(run["words"][str(h)]).split(R["TRIPLE"])
    assert len(parts) > n
    assert all(len(g) == len(set(g)) and set(g) <= {3, 4, 5} for g in parts[:n])
    return parts[:n]


def predict():
    """Use only the earlier +21 books and branch rules to build the tables."""
    named, external = {}, {}
    for j, (lab, extra) in enumerate(
        zip(R["archive"](), R["archive"]("second"), strict=True)
    ):
        sites = lab["sites"]
        p, h = sites[:2]
        chart = {int(k): v for k, v in lab["chart"].items()}
        code = 3 + chart[h][1].index(p)
        old = lab["runs"] | extra["runs"]
        external[j] = tuple(
            sum(x != code for x in group) % 2 for group in groups(old["FS21"], h, 96)
        )
        options = R["invert"](chart, sites)
        for tag in TAGS:
            arms = R["meter"](chart, sites, options, old[tag + "21"])[2]
            for u in (0, 1, 2):
                named[j, tag, u] = R["forecast"](chart, sites, arms, u)
            # +9 is tested in the window eight turns later.
            named[j, tag, 9] = named[j, tag, 2]
    return named, external


def anonymous(named, external):
    expected = {}
    for (j, tag, u), payments in named.items():
        if u in (2, 9):
            start = 29 if u == 2 else 37
            outside = external[j][start - 1 : start + 59]
            stream = tuple(a ^ b for a, b in zip(payments, outside, strict=True))
            for r in range(8):
                expected[j, tag, u, r] = stream[r : r + 52]
    return expected


def distance(table, n):
    rows = [int("".join(map(str, seq[:n])), 2) for seq in table.values()]
    return min((x ^ y).bit_count() for x, y in combinations(rows, 2))


def minimum_queries(rows):
    """Decision tree depth with strictly increasing queries through H turn 67."""

    @cache
    def depth(candidates, first):
        if len(candidates) == 1:
            return 0
        best = 100
        for i in range(first, 39):
            yes = tuple(k for k in candidates if rows[k][i])
            if len(yes) in (0, len(candidates)):
                continue
            no = tuple(k for k in candidates if not rows[k][i])
            best = min(best, 1 + max(depth(yes, i + 1), depth(no, i + 1)))
        return best

    return depth(tuple(rows), 0)


def minimum_fixed(rows):
    """Cover all row pairs by columns, branching on a pair that must split."""
    pairs = tuple(combinations(rows.values(), 2))
    choices = [sum(1 << i for i in range(39) if a[i] != b[i]) for a, b in pairs]

    @cache
    def cost(needed):
        if not needed:
            return 0
        forced = min(needed, key=int.bit_count)
        assert forced
        return 1 + min(
            cost(tuple(m for m in needed if not (m >> i & 1)))
            for i in range(39)
            if forced >> i & 1
        )

    return cost(tuple(sorted(set(choices))))


def decoder(named):
    rows = {(j, tag): v for (j, tag, u), v in named.items() if u == 1}
    assert rows[1, "YS"][:38] == rows[1, "WS"][:38]
    assert minimum_queries(rows) == 6 and minimum_fixed(rows) == 10
    result = {read_ten(v): k for k, v in rows.items()}
    assert len(result) == 16
    return result


def read_ten(v):
    return tuple(v[i - 29] for i in QUESTIONS)


def collisions(records, u):
    rows = [(k[:2], v) for k, v in records.items() if k[2] == u]
    return {frozenset((i, j)) for (i, x), (j, y) in combinations(rows, 2) if x == y}


def register(word, pieces, first):
    """All possible incoming delimiters at P and observable door pairs."""
    scores = []
    for delimiter in (3, 4, 5):
        divided = word.split(bytes([delimiter]))
        if len(divided) <= first + len(pieces) - 1:
            continue
        issues = divided[first - 1 : first - 1 + len(pieces)]
        for pay in range(3):
            for receive in (3, 4, 5):
                mismatch = sum(
                    abs(a.count(pay) - b.count(receive))
                    for a, b in zip(issues, pieces, strict=True)
                )
                scores.append((mismatch, delimiter, pay, receive))
    return sorted(scores)


def check():
    named, external = predict()
    exact = decoder(named)
    table = anonymous(named, external)
    assert len(table) == 256
    assert [distance(table, n) for n in (37, 38, 51, 52)] == [0, 1, 3, 4]
    index = {word: k for k, word in table.items()}
    seen = set()
    recorded = {}
    total = prices = count = 0
    rival = [100, 100]
    window = [100, 100]
    for j, (prior, extra, fresh, priced) in enumerate(
        zip(
            R["archive"](),
            R["archive"]("second"),
            archive("answers"),
            archive("priced"),
            strict=True,
        )
    ):
        sites = prior["sites"]
        p, h = sites[:2]
        chart = {int(k): v for k, v in prior["chart"].items()}
        code = 3 + chart[h][1].index(p)
        for lab in fresh, priced:
            assert lab["sites"] == sites and lab["w"] == prior["w"]
            routing = {int(k): v for k, v in lab["chart"].items()}
            assert all(routing[u] == chart[u] for u in sites)
            for key in lab["runs"]:
                total += R["replay"](lab, routing, key, {})
        old = prior["runs"] | extra["runs"]
        runs = old | fresh["runs"]
        for tag in TAGS:
            original = R["before"](old[tag + "21"], sites)
            label = exact[
                read_ten(
                    R["contact"](
                        bytes.fromhex(runs[tag + "1"]["words"][str(h)]), code, 67
                    )[28:]
                )
            ]
            assert label == (j, tag)
            for u in (0, 1, 2, 9):
                key = tag + str(u)
                run = runs[key] if u < 9 else priced["runs"][key]
                assert R["before"](run, sites) == original
                start = 37 if u == 9 else 29
                pieces = groups(run, h, start + 59)[-60:]
                observed = tuple(int(code in g) for g in pieces)
                recorded[j, tag, u] = observed
                if u in (1, 2):
                    assert observed == named[label + (u,)]
                if u < 2:
                    continue
                receipt = priced["runs"][key]
                if u == 2:
                    assert run == {k: v for k, v in receipt.items() if k != "offer"}
                parity = tuple(len(g) % 2 for g in pieces)
                assert parity == tuple(
                    a ^ b
                    for a, b in zip(
                        named[j, tag, u],
                        external[j][start - 1 : start + 59],
                        strict=True,
                    )
                )
                for r in range(8):
                    answer = index[parity[r : r + 52]]
                    assert answer == (j, tag, u, r)
                    seen.add(answer)
                    local = register(
                        bytes.fromhex(run["words"][str(p)]),
                        pieces[r : r + 52],
                        start + r,
                    )
                    assert local[0] == (0, 4 + answer[0], answer[0] + 1, 4)
                    window[j] = min(window[j], local[1][0])
                loc, setting, grant, _ = index[parity[:52]]
                assert observed == named[loc, setting, grant]
                match = register(bytes.fromhex(run["words"][str(p)]), pieces, start)
                assert match[0] == (0, 4 + loc, loc + 1, 4)
                assert match[1][0] > 0
                rival[loc] = min(rival[loc], match[1][0])
                assert chart[p][1].index(h) + 3 == 4 + loc
                assert chart[p][0].index(h) == loc + 1 and code == 4
                count += len(observed)
                # The paid job is on a copy at P, after funding and before service.
                bill = receipt["offer"]
                assert bill["requests"][0].count("1") == 357 - grant
                bank = Counter({p: 4 + grant})
                R["APP"]["purchase"](chart, bank, {p: 0}, (p,), bill)
                prices += 1
    assert set(index.values()) == seen
    assert recorded == named
    assert collisions(recorded, 0) == {
        frozenset(((0, "YX"), (1, "FS"))),
        frozenset(((0, "WX"), (1, "VS"))),
    }
    assert collisions(recorded, 2) == {frozenset(((0, "YX"), (1, "VS")))}
    assert all(
        recorded[0, a, 1][2] == 0 and recorded[1, b, 1][2] == 1
        for a, b in (("YX", "FS"), ("WX", "VS"))
    )
    return total, len(exact), len(seen), count, prices, tuple(rival), tuple(window)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
