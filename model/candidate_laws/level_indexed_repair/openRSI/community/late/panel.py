"""Ten preparations of A at observer 0, with the original four as controls."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

LATE = (
    Path(__file__).resolve().parents[3]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/local/late"
)
PAIRS = (
    (19, 19),
    (19, 29),
    (19, 23),
    (23, 14),
    (7, 19),
    (7, 14),
    (10, 14),
    (23, 23),
    (10, 61),
    (7, 10),
)
COSTS = (4, 10, 17)
POSITIONS = (4, 5, 22, 30, 39)
CODES = (
    "PPPRP",
    "PPPPP",
    "RPPPP",
    "RRPPP",
    "RPPRP",
    "RRPRP",
    "RRRPP",
    "RPRPP",
    "RPRPR",
    "RRRRP",
)


def signs(word):
    return "".join("P" if k < 3 else "R" for k in word)


def project(word, positions):
    return "".join(word[i - 1] for i in positions)


def channel_counts(row, word):
    counts = Counter()
    for k in word:
        if k < 3:
            counts[("pay", row["near"][0][k])] += 1
        else:
            counts[("receive", row["order"][0][k - 3])] += 1
    return counts


def suffix(ids, parent, bank):
    return [
        bank.words(i)[int(parent.credit[i] + parent.debit[i]) :].tobytes() for i in ids
    ]


def replay(S, row, traversal):
    OP, A = S["OP"], S["A"]
    reserve, admit, prior = S["reserve"], S["admit"], S["prior"]
    ledger = S["L"]["AUDIT"]["ledger"]
    ids, opening = OP["setup"](202, row["reverse"], 1478)
    assert ids == row["ids"] and ids[0] == 0 and opening.bea == 5
    assert opening.near[ids].tolist() == row["near"]
    assert opening.priority[ids].tolist() == row["order"]
    root, dates = OP["release"](opening, ids, OP["PULSES"]["A"], traversal)
    assert root.settled and dates == row["at"] and not root.remaining
    assert [root.words(u).tobytes().hex() for u in ids] == row["words"]
    assert S["size"](root) == 87706 and PAIRS[:4] == A["SITES"]
    previous = prior(root)
    root_hands = tuple(root.hand[ids].tolist())
    trials = []
    for pair in PAIRS:
        bank = reserve(root, pair)
        admit(bank, pair, reverse=traversal)
        assert bank.settled and not bank.remaining and prior(bank) == previous
        assert bank.stock[0] == root.stock[0] and bank.hand[0] == root.hand[0]
        assert (bank.sent[0] == root.sent[0]).all()
        prep = suffix(ids, root, bank)
        assert prep[0] == b""
        hands, _ = ledger(
            row, root_hands, prep, Counter(ids.index(i) for i in pair), {}, {}
        )
        assert hands == tuple(bank.hand[ids].tolist())
        replies = {}
        for n in COSTS:
            b = reserve(bank, {0: n})
            admit(b, {0: n}, reverse=traversal)
            assert b.settled and not b.remaining
            assert b.funding_log[0, 87706] == (n,)
            tail = suffix(ids, bank, b)
            final, _ = ledger(row, hands, tail, {0: n}, {}, {})
            assert final == tuple(b.hand[ids].tolist())
            t = S["run"](bank, traversal, ((0, 0, n),))
            assert bytes(t["word"]) == tail[0]
            assert t["marks"] == b.front[0, bank.credit[0] : b.credit[0]].tolist()
            assert t["fields"] == S["fields"](b)
            t["all_words"] = [w.hex() for w in tail]
            replies[str(n)] = t
        trials.append(dict(pair=pair, prep=[w.hex() for w in prep], replies=replies))
    return dict(
        priority=row["reverse"],
        ids=ids,
        prior=dict(
            entries=len(previous[0]),
            word_sha256=sha256(previous[0]).hexdigest(),
            front_sha256=sha256(previous[1]).hexdigest(),
            fields=previous[2],
            grants=previous[3],
        ),
        trials=trials,
    )


def check(row, data, archived):
    trials = data["trials"]
    for i in range(4):
        t = dict(trials[i]["replies"]["4"])
        del t["all_words"]
        assert json.loads(json.dumps(t)) == archived[i]["single"]
    tables = {}
    for n in COSTS:
        replies = [test["replies"][str(n)] for test in trials]
        words = [t["word"] for t in replies]
        v = [signs(w) for w in words]
        counts = [channel_counts(row, w) for w in words]
        if n in (4, 17):
            assert len(set(map(len, v))) == 1
            assert len(v[0]) == {4: 12, 17: 41}[n]
            assert all(c == counts[0] for c in counts)
        if n == 4:
            xy = [(s[3] == "R", s[6] == "P") for s in v]
            assert xy[:4] == [divmod(i, 2) for i in range(4)]
            assert xy[4] == xy[7] == xy[2] == (1, 0)
            assert v[2][7] == "P" and v[4][7] == "R"
            assert len({project(s, (4, 7, 8)) for s in v[:5]}) == 5
            assert len(set(v)) == 5
            for i, j in [(2, 7), (3, 6)]:
                assert all(
                    replies[i][k] == replies[j][k]
                    for k in replies[i]
                    if k != "all_words"
                )
        if n == 10:
            for i, j in [(2, 7), (3, 6)]:
                assert counts[i] == counts[j]
                assert v[i][:21] == v[j][:21]
                assert v[i][21:23] == "PR" and v[j][21:23] == "RP"
                assert v[i][23:] == v[j][23:]
                assert replies[i]["marks"] == replies[j]["marks"]
        if n == 17:
            assert tuple(project(s, POSITIONS) for s in v) == CODES
            assert len(set(CODES)) == 10
            assert len({s[:3] + s[4 if s[:3] == "RPR" else 3] for s in CODES}) == 10
            for i, j, difference in [
                (0, 1, [30, 33]),
                (1, 2, [4, 7]),
                (2, 3, [5, 8]),
                (2, 7, [22, 25]),
                (7, 8, [39, 40]),
            ]:
                assert [
                    z + 1
                    for z, (a, b) in enumerate(zip(v[i], v[j], strict=True))
                    if a != b
                ] == difference
            adaptive = []
            for s in v:
                first = project(s, (4, 5, 22))
                adaptive.append(first + s[38 if first == "RPR" else 29])
            assert len(set(adaptive)) == 10
            # No four fixed directions suffice to distinguish all ten here.
            informative = [j + 1 for j, col in enumerate(zip(*v)) if len(set(col)) > 1]
            assert all(
                len({project(s, p) for s in v}) < 10
                for p in combinations(informative, 4)
            )
        tables[n] = v, counts
    return tables


def main():
    S = run_path(str(LATE / "silent.py"))
    archive = json.loads(decompress(S["ARCHIVE"].read_bytes()))
    rows = [
        r
        for r in json.loads(decompress(S["L"]["PATH"].read_bytes()))
        if r["key"] == "A"
    ]
    assert [r["reverse"] for r in rows] == [False, True]
    books = []
    first = None
    for row in rows:
        data = replay(S, row, False)
        assert data == replay(S, row, True)
        tables = check(row, data, archive["A" + str(int(row["reverse"]))])
        if first is None:
            first = tables
        assert tables == first
        books.append(data)
    raw = json.dumps(books, separators=(",", ":"), sort_keys=True)
    assert (
        sha256(raw.encode()).hexdigest()
        == "7d3cb56cfd2212c801123ee20807a1d8a218bf7bbf1d84988ad262dc2446120d"
    )
    for i, pair in enumerate(PAIRS):
        print(
            pair,
            project(first[4][0][i], (4, 7, 8)),
            project(first[10][0][i], (18, 22)),
            CODES[i],
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run this script with assertions and no arguments.")
    main()
