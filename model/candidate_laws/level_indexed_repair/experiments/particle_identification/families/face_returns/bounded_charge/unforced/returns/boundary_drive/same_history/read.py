"""Compare the two strong-field responses after removing the same mobile surplus."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RETURNS = HERE.parents[1]
OUTLET = RETURNS.parents[1] / "outlet_fraction"
WATCH = (3048, 3225, 3227, 2877)
CENTER = WATCH[0]


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def check_books(book, sites, rows, stock_start, stock_end, first_hands, final_hands,
                prefix=None):
    counts = dict(zip(sites, book["counts"], strict=True))
    watched = book["watched"]
    assert set(watched) == set(map(str, WATCH))
    for u in sites:
        tally = counts[u]
        assert len(tally) == 6 and all(type(x) is int and x >= 0 for x in tally)
        debit, credit = sum(tally[:3]), sum(tally[3:])
        assert stock_start[u] + credit - debit == stock_end[u]
        initial = first_hands[u]
        full, rem = divmod(debit, 3)
        assert final_hands[u] == (initial + rem) % 3
        assert tally[:3] == [full + ((k - initial) % 3 < rem) for k in range(3)]
        peers = sorted(v for v in rows[u] if v in rows)
        for slot, v in enumerate(peers):
            assert tally[3 + slot] == counts[v][rows[v].index(u)]
        assert not any(tally[3 + len(peers):])
        if u not in WATCH:
            continue
        local = watched[str(u)]
        prior = prefix[str(u)] if prefix else {"credit": 0, "debit": 0}
        assert (local["credit"], local["debit"]) == (prior["credit"] + credit, prior["debit"] + debit)
        words = bytes.fromhex(local["words"])
        assert len(words) == debit + credit
        assert Counter(x % 8 for x in words) == Counter(dict(enumerate(tally)))
        hand, stock = initial, stock_start[u]
        for x in words:
            k = x % 8
            if k < 3:
                assert k == hand and stock > 1
                hand = (k + 1) % 3
                stock -= 1
            else:
                stock += 1
        assert (hand, stock) == (final_hands[u], stock_end[u])
    for v in WATCH[1:]:
        for u, w in ((CENTER, v), (v, CENTER)):
            k = rows[u].index(w)
            slot = 3 + sorted(h for h in rows[w] if h in rows).index(u)
            sent = [x >> 3 for x in bytes.fromhex(watched[str(u)]["words"]) if x % 8 == k]
            received = [x >> 3 for x in bytes.fromhex(watched[str(w)]["words"]) if x % 8 == slot]
            assert sent == received
    return counts


def verify(certify=False):
    old = run_path(str(RETURNS / "read.py"))
    names, rows, q, _ = old["OLD"]["PROFILE"]["study"]()
    ids = {str(2 * h + lane): 2 * i + lane for i, h in enumerate(names) for lane in (0, 1)}
    entry = load(old["OLD"]["UN"] / "seeds202.json.gz")["1480"]
    old["retained"](entry, ids, rows, q)
    sites = sorted(rows)
    outlets = [(u, k) for u in sites for k, v in enumerate(rows[u]) if v not in rows]
    assert len(sites) == 6426 and len(outlets) == 430
    panels = dict(zip(("alternating", "first-half"),
                      run_path(str(OUTLET / "two_meters/read.py"))["masks"](outlets), strict=True))
    data = load(HERE / "books.json.gz")
    assert (data["seed"], data["level"], data["placement"], data["scale"]) == (1480, 202, 1, 8192)
    assert data["sites"] == sites and set(data["cuts"]) == {"247", "251"}
    assert data["addresses"] == {str(u): str(2 * names[u // 2] + u % 2) for u in WATCH}
    initial_hands = dict(zip(sites, data["openingHand"], strict=True))
    assert all(h in range(3) for h in initial_hands.values())
    cut_counts, drive_counts, currents = {}, {}, {}
    closures = {}
    uniform = dict.fromkeys(sites, 1)
    carried = {u: 1 + int(u == CENTER) for u in sites}
    for j in (247, 251):
        cut = data["cuts"][str(j)]
        prefix = cut["prefix"]
        assert set(cut["arms"]) == set(panels)
        hands = dict(zip(sites, prefix["hand"], strict=True))
        cut_counts[j] = check_books(prefix, sites, rows, dict.fromkeys(sites, 4), carried,
                                    initial_hands, hands)
        assert prefix["sink"] == 3 * len(sites) - 1
        assert prefix["sink"] == sum(cut_counts[j][u][k] for u, k in outlets)
        assert prefix["watched"][str(CENTER)]["credit"] == {247: 769, 251: 771}[j]
        for arm, panel in panels.items():
            book = cut["arms"][arm]
            funding = Counter(u for u, _ in panel)
            start = {u: 1 + 8192 * funding[u] for u in sites}
            end_hands = dict(zip(sites, book["closingHand"], strict=True))
            tally = check_books(book, sites, rows, start, uniform, hands, end_hands, prefix["watched"])
            closures[j, arm] = end_hands
            drive_counts[j, arm] = tally
            collected = sum(tally[u][k] for u, k in outlets)
            assert book["sink"] - prefix["sink"] == collected + 1 == 215 * 8192 + 1
            currents[j, arm] = tuple(tally[v][rows[v].index(CENTER)] - tally[CENTER][rows[CENTER].index(v)]
                                     for v in WATCH[1:])
    # Date the four bridging payments using the original native walk.
    step = Counter()
    expected_tail = {str(u): bytearray() for u in WATCH}
    local = {u: dict(data["cuts"]["247"]["prefix"]["watched"][str(u)]) for u in WATCH}
    for payer, payee, sent, received, debit, credit in entry["lastWalk"][247:251]:
        u, v = ids[payer], ids[payee]
        assert rows[u][sent % 8] == v
        assert received % 8 == 3 + sorted(rows[v]).index(u) and sent >> 3 == received >> 3
        step[u, sent % 8] += 1
        step[v, received % 8] += 1
        expected_tail[str(u)].append(sent)
        expected_tail[str(v)].append(received)
        local[u]["debit"] += 1
        local[v]["credit"] += 1
        assert (local[u]["debit"], local[v]["credit"]) == (debit, credit)
    for u in WATCH:
        a, b = [data["cuts"][j]["prefix"]["watched"][str(u)] for j in ("247", "251")]
        assert b["words"] == a["words"] + expected_tail[str(u)].hex()
    for arm in panels:
        early, late = (drive_counts[j, arm] for j in (247, 251))
        assert closures[247, arm] == closures[251, arm]
        for u in sites:
            for k in range(6):
                assert cut_counts[251][u][k] - cut_counts[247][u][k] == step[u, k]
                assert early[u][k] - late[u][k] == step[u, k]
            for k, v in enumerate(rows[u]):
                if v not in rows:
                    assert early[u][k] == late[u][k]
                else:
                    back = rows[v].index(u)
                    assert early[u][k] - early[v][back] == late[u][k] - late[v][back]
        assert currents[247, arm] == currents[251, arm]
        print(arm, "inward net crossings at 3048 from 3225,3227,2877:", currents[247, arm],
              "paid debits at 247/251:", *(sum(sum(t[:3]) for t in counts.values()) for counts in (early, late)))
    if certify:
        _, bands = run_path(str(HERE.parent / "certificate.py"))["certify"](net_crossings=True)
        for (j, arm), measured in currents.items():
            for v, value in zip(WATCH[1:], measured, strict=True):
                _, (lo, hi) = bands[{"alternating": arm, "first-half": "contiguous"}[arm], v]
                assert lo <= value <= hi
        print("Both dates lie inside all six independent net-current certificates.")
    return currents


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--certificate"]):
        raise SystemExit("Enable assertions. --certificate also checks the independent all-hand bounds.")
    verify(certify=bool(sys.argv[1:]))
