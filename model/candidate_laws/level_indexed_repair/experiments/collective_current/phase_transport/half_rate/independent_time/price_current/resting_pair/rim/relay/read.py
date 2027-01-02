"""Make X's forecast from its two local payers, then reveal the return tickets."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE.parent / "read.py"))
T = run_path(str(HERE.parent / "timing.py"))
U, C, X, H = T["ROUTE"][:4]
J = 65155
DIGESTS = {
    "one": "c5d7f5343a6d3d2d4a88a89cf47a326f3c96fdcbcf72681daa327c0cee2bd49b",
    "six": "b643319776fe002030fa2cc877009918d967196c13375a0010fc7249a22515c6",
}


def code(a, b):
    """Exactly two payer addresses from X. No bill, rim location or response."""
    d, x, h = int(a == J), int(b == J), int((a, b) == (H, J))
    return (11 + d, 0, 0, h, x, 1), 7 + d + x, 15 + d + x + h


def head(word, k):
    """Stop immediately at credit k, even in the middle of a group."""
    m = 0
    for j, op in enumerate(word):
        if op >= 3:
            m += 1
            if m == k:
                return word[: j + 1]
    raise AssertionError("Missing receipt")


def forecast(chart, prefix):
    peers = chart[X][1]
    payers = [peers[op - 3] for op in prefix if op >= 3]
    assert len(payers) == 19 and prefix[-1] >= 3
    pair = tuple(payers[-2:])
    return pair, code(*pair)


def route(chart, q, initial=False):
    """Score from independent ticket ordinals in the actual four books."""
    if initial:
        # The original Y,H controls may start with a pending job at X.
        # Read only grouped contacts there, allowing extra initial issues.
        words = {u: q[u][:200] for u in set(T["ROUTE"])}
        sent, got, _, issued = T["A"]["ledger"](chart, words, set(words))
    else:
        sent, got, _, issued = T["A"]["ledger"](chart, q, set(T["ROUTE"]), 42)
    path = []
    waits = []
    i = 11
    for a, b in pairwise(T["ROUTE"]):
        k = next(t for t in range(i, 43) if (a, t, b) in issued)
        key = issued[a, k, b]
        waits.append(k if a == U else k - i)
        path.append(key[2])
        i, mark = got[key]
        assert sent[key] == (k, mark)
    return tuple(waits), path[-1], i, tuple(path)


def index(word, op, k):
    p = -1
    for _ in range(k):
        p = word.index(op, p + 1)
    return p


def past(chart, q, n):
    """The four books through the signed ancestors of intake n at U."""
    words = {w: q[w] for w in set(T["ROUTE"])}
    pos = Counter()

    def include(u, j):
        while pos[u] < j:
            op = words[u][pos[u]]
            pos[u] += 1
            if op >= 3:
                v = chart[u][1][op - 3]
                if v in words:
                    k = words[u].count(op, 0, pos[u])
                    include(v, index(words[v], chart[v][0].index(u), k) + 1)

    ends = [
        list(g)[-1][0] + 1
        for received, g in groupby(enumerate(words[U]), lambda z: z[1] >= 3)
        if received
    ]
    include(U, ends[n - 1])
    return {w: word[: pos[w]] for w, word in words.items()}


def first_diff(a, b):
    return next(i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y)


def before(chart, q, k, end):
    # Check a positive causal chain from the X prefix to U via X → C and C → U.
    def leg(a, b, n):
        i = index(q[a], chart[a][0].index(b), n)
        j = index(q[b], 3 + chart[b][1].index(a), n)
        return i, j

    out, receipt = leg(X, C, k)
    pay, _ = leg(C, U, end)
    return len(head(q[X], 19)) <= out and receipt < pay


def trials(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    runs = {}
    for site, (u, readers, pages) in zip(
        sorted(BOOK["layout"]()[1]), json.loads(raw), strict=True
    ):
        assert u == site and len(pages) == 4
        for arm, page in enumerate(pages):
            runs[site, arm] = BOOK["decode"](readers, page)
    return runs


@cache
def clock():
    chart, at, panel, examples = T["MEM"]["setup"](0)
    return T["R"]["train"](chart, at, panel, examples), chart, at, panel


def difference(chart, base, first):
    # Three eight-vs-seven conflicts on neither. U's own records contain
    # *both* terminal contacts at the same two intakes on both histories.
    def inspect(q):
        _, got, _, _ = T["A"]["ledger"](chart, q, {U}, 42)
        return [got[C, U, k][0] for k in (7, 8)]

    blank = base[None, 0]
    assert inspect(blank) == [15, 17]
    assert route(chart, blank)[-1] == (6, 6, 6, 7, 8, 8)
    for u in (64844, 65238, 65256):
        sample = first[u, 0]
        assert first_diff(blank[U], sample[U]) == 97 and inspect(sample) == [15, 17]
        assert route(chart, sample)[-1] == (6, 6, 6, 7, 7, 7)
    for i in (1, 2):
        original, sample = base[None, i], first[63134, i]
        assert first_diff(original[U], sample[U]) == 41
        assert inspect(original) == [15, 16] and inspect(sample) == [14, 16]
    # Even if the bill is handed to X, no earlier local prefix suffices.
    hard = first[65256, 0]
    assert first_diff(blank[X], hard[X]) == 37
    assert len(head(blank[X], 19)) == len(head(hard[X], 19)) == 37
    assert past(chart, blank, 14) == past(chart, hard, 14)
    assert len(past(chart, hard, 14)[X]) == 32
    assert past(chart, blank, 15) != past(chart, hard, 15)
    # Even the full books through credit 19 leave an ambiguity at
    # the other three stations. Only X resolves its last tie then.
    for station in (C, U, H):
        seen = {}
        for k, q in first.items():
            date = route(chart, q)[2]
            seen.setdefault(head(q[station], 19), set()).add(date)
        assert any(len(vals) > 1 for vals in seen.values())
    # Exhaust all fixed individual payer slots through 19. No date is
    # identifiable from one of these at any of the four path stations.
    labels = {k: route(chart, q)[2] for k, q in first.items()}
    for w in set(T["ROUTE"]):
        rows = [
            ([op for op in head(q[w], 19) if op >= 3], labels[k])
            for k, q in first.items()
        ]
        for j in range(19):
            by_slot = {}
            for row, date in rows:
                by_slot.setdefault(row[j], set()).add(date)
            assert any(len(vals) > 1 for vals in by_slot.values())


def controls(chart):
    """Change both apparatus and opening on previously observed releases."""
    for name, rates in (("second.json.gz", (12, 20)), ("receipts.json.gz", (10, 17))):
        joint = Counter()
        dates = Counter()
        for rev, flip, trial, readers, arms in T["PREV"]["retrieve"](name):
            if rev or flip:
                continue
            for arm, record in enumerate(arms):
                q = BOOK["decode"](readers, record[3])
                pair, pred = forecast(chart, head(q[X], 19))
                obs = route(chart, q, initial=name == "receipts.json.gz")
                assert before(chart, q, obs[3][-2], obs[1])
                joint[trial] += pred == obs[:3]
                dates[trial] += pred[-1] == obs[2]
                if trial == 3 and arm == 1:
                    assert (
                        pair == (C, H) and pred[1:] == (7, 15) and obs[1:3] == (8, 15)
                    )
                if trial == 1 and arm == 1:
                    assert (
                        pair == (J, H) and pred[1:] == (8, 16) and obs[1:3] == (9, 17)
                    )
        print(name, "transfer joint, dates", dict(joint), dict(dates))
        assert (joint.total(), dates.total()) == rates


def run():
    chart = BOOK["layout"]()[0]
    assert chart[X][1] == (C, H, J)
    prices = T["predictions"]()
    first = {(u, i): q for u, i, q in BOOK["trials"]()}
    base = {(None, i): q for i, q in enumerate(BOOK["controls"]())}
    assert len(base) == 4 and len(first) == 120
    difference(chart, base, first)
    controls(chart)
    previous = {}
    for tag, runs in (
        ("original", base),
        ("+3", first),
        ("+1", trials("one")),
        ("+6", trials("six")),
    ):
        if tag == "+6":
            hard = runs[65198, 0]
            assert first_diff(base[None, 0][X], hard[X]) == 37
            assert len(head(hard[X], 19)) == 37
        if tag != "original":
            assert first.keys() == runs.keys()
        # No target prefix, or even the name of the arm, enters forecast.
        locked = {k: forecast(chart, head(q[X], 19)) for k, q in runs.items()}
        measured = {}
        outcomes = Counter()
        scores = Counter()
        for k, q in runs.items():
            u, i = k
            pair, pred = locked[k]
            observed = route(chart, q)
            schedule, ticket, date, path = observed
            measured[k] = date
            assert before(chart, q, path[-2], ticket)
            scores["before7"] += before(chart, q, 7, 7)
            outcomes[pair, schedule, ticket, date] += 1
            bill = prices[i]
            scores["bill"] += bill == date
            scores["waits"] += pred[0] == schedule
            scores["ticket"] += pred[1] == ticket
            scores["intake"] += pred[2] == date
            scores["joint"] += pred == observed[:3]
            scores["gains"] += pred[2] == date != bill
            scores["losses"] += pred[2] != date == bill
            one_bit = 16 if i == 3 else 15 + int(pair[-1] == J) * (2 if i == 0 else 1)
            scores["bill+bit"] += one_bit == date
            if pred != observed[:3]:
                print("Miss", tag, k, pair, pred, observed)
            if tag == "+3":
                previous[k] = pair, observed
            if tag in ("+1", "+6"):
                p, z = previous[k]
                scores["pair change"] += p != pair
                scores["route change"] += observed != z
                scores["intake change"] += date != z[2]
        exceptions = {k for k, t in measured.items() if t != prices[k[1]]}
        old = {(63134, 1), (63134, 2), (64844, 0), (65238, 0), (65256, 0)}
        expected = {"+3": old, "+6": old | {(64842, 0), (65198, 0), (65212, 0)}}
        assert exceptions == expected.get(tag, set())
        assert scores["before7"] == scores["joint"] == scores["bill+bit"] == len(runs)
        assert (
            scores["pair change"]
            == scores["route change"]
            == scores["intake change"]
            == {"+1": 5, "+6": 3}.get(tag, 0)
        )
        print(tag, scores, outcomes, flush=True)
        yield tag, runs, measured


def certificate(chart, cal, at, panel, q, target):
    """Certify the route independently of the longer alternating run."""
    prefix = T["MEM"]["through"](q[U], 11, chart, C)
    key, stub, date, valid = T["price_route"](
        cal, chart, panel, prefix, {w: q[w] for w in panel - {U}}
    )
    sent, got, n, _ = T["A"]["ledger"](chart, q, panel, 42)
    assert (
        valid
        and key[:2] == (C, U)
        and sent[key] == stub
        and got[key] == (date, stub[1])
    )
    assert date == target <= 17
    edges = T["A"]["matched"](sent, got)
    T["R"]["witness"](edges)
    # Each intact alternating gap is tested independently. The original
    # reader can reject a later payer set before reporting the earlier gaps.
    paths = {(u, i, v): j for (u, v, _), (i, j) in edges.items()}
    assert len(paths) == len(edges)
    p, s = at[2045], at[1941]
    for i in range(1, 22):
        a, b = (p, s) if i % 2 else (s, p)
        j = paths.get((U, i, b))
        if j is None or paths.get((b, j, U)) != i + 1:
            return i - 1, "contact"
        if set(n[U, i]) & {p, s} != {a} or set(n[U, i + 1]) & {p, s} != {b}:
            assert {p, s} <= set(n[U, i + 1])
            return i - 1, "pair"
        terms = (("h", U, n[U, i]), ("f", U, b), ("h", b, n[b, j]), ("f", b, U))
        assert T["R"]["compare"](cal, terms, cal[2])
    return 21, "pass"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for tag, runs, actual in list(run()):
        cal, sites, at, panel = clock()
        certified = {
            k: certificate(sites, cal, at, panel, q, actual[k]) for k, q in runs.items()
        }
        print("Equal gaps", tag, Counter(certified.values()), flush=True)
        early = {k: v for k, v in certified.items() if v != (21, "pass")}
        expected = {(64170, i): (19, "pair") for i in range(4)}
        expected.update(
            {
                (65238, 2): (19, "pair"),
                (65238, 3): (19, "pair"),
                (65256, 3): (19, "pair"),
                (65244, 3): (17, "pair"),
                (64842, 3): (17, "contact"),
            }
        )
        assert early == (expected if tag == "+6" else {})
