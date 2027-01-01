"""Recover the two clocks from the complete causal past, including the first 97 units."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "tariffs.py"))
U = run_path(str(HERE / "transfer_clock.py"))
G = U["G"]
R, F, T = K["R"], K["F"], K["T"]
READERS = (7, 18)
CONTROL = (473, 2, 2, 475, 2, 26, 52, 59, 2, 31, 471, 2, 2)
SHORT = (241, 1, 1, 244, 1, 13, 27, 31, 1, 17, 240, 1, 1)
COMMON = (361, 10, 10, 339, 2, 39, 10, 68, 3, 1, 318, 1, 11)
TWO = (1266, 5, 96, 1183, 40, 93, 102, 317, 5, 71, 1080, 5, 6)
THIRD = (490, 1, 36, 428, 18, 1, 48, 75, 1, 11, 426, 1, 11)


def past(books, roster, sink):
    # A vertex is a local version. Use only local sequence and matched
    # directed tickets. Queue order never supplies a comparison.
    sends, gets = {}, {}
    pred = defaultdict(list)
    values = {7: [None], 18: [None]}
    index = {}
    for u, word in books.items():
        count = Counter()
        totals = [0] * 6
        for i, op in enumerate(word, 1):
            e = u, i
            pred[e] = [(u, i - 1)] if i > 1 else []
            v = roster[u][op >= 3][op % 3]
            count[op] += 1
            if v != sink:
                key = (u, v, count[op]) if op < 3 else (v, u, count[op])
                ledger = sends if op < 3 else gets
                assert key not in ledger
                ledger[key] = e
            if u in READERS:
                totals[roster[u][0].index(v) + (3 if op < 3 else 0)] += 1
                if op >= 3:
                    index[e] = len(values[u])
                    values[u].append(tuple(totals))
    assert sends.keys() == gets.keys()
    back = {b: sends[k] for k, b in gets.items()}
    for b, a in back.items():
        pred[b].append(a)
    future = defaultdict(list)
    for e, ps in pred.items():
        for a in ps:
            future[a].append(e)
    missing = {k: len(v) for k, v in pred.items()}
    queue = deque(k for k, n in missing.items() if not n)
    known = {}
    gaps = {}
    while queue:
        e = queue.popleft()
        marks = {h: max((known[a][h] for a in pred[e]), default=0) for h in READERS}
        if e in index:
            marks[e[0]] = index[e]
            i, j = marks[7], marks[18]
            if i and j:
                s = 1 if e[0] == 18 else -1
                gaps[s, i, j] = G["gap"](values[7][i], values[18][j], s)
        known[e] = marks
        for other in future[e]:
            missing[other] -= 1
            if not missing[other]:
                queue.append(other)
    assert len(known) == len(pred)
    return gaps, back, values


def joined(prefix, shots):
    books = defaultdict(bytearray)
    for page in [prefix, *shots]:
        for u, s in page.items():
            books[int(u)].extend(bytes.fromhex(s))
    return books


def margin(gaps, price):
    return min(G["dot"](v, price) for v in gaps.values())


def short(row, opening, paths, books, roster):
    gaps, _, values = past(books, roster, opening["sink"])
    peers = {}
    for h in READERS:
        assert bytes(books[h]) == bytes(
            (3 if e["kind"] == "credit" else 0)
            + roster[h][e["kind"] == "credit"].index(
                roster[h][0][K["GATE"].index(e["gateway"])]
            )
            for e in R["journal"](row, h)[1:]
        )
        peers[h] = K["scores"](row, h)[1]
    seq, _ = K["serial"](row, opening, paths, peers)
    for i, j, s in seq + K["direct"](row):
        gaps[s, i, j] = G["gap"](values[7][i], values[18][j], s)
    assert margin(gaps, SHORT) >= 1 and margin(gaps, CONTROL) >= 2
    assert max(G["dot"](v, CONTROL[1:7]) for v in values[7][1:]) <= 21718
    assert max(G["dot"](v, CONTROL[7:]) + 473 for v in values[18][1:]) <= 21718


def verify(data, routes):
    raw = decompress((HERE / "gateway_prefix.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9"
    )
    prefixes = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    fresh = decompress((HERE / "eighty.json.gz").read_bytes())
    assert (
        sha256(fresh).hexdigest()
        == "a413ad64a1b5a2b51dfdd6d34d2d0a4c337012e5f9a562a1d006a4212bf43508"
    )
    extra = decompress((HERE / "third.json.gz").read_bytes())
    assert sha256(extra).hexdigest() == T["DIGEST"]
    added = json.loads(extra)
    assert prefixes.keys() == data.keys() == prior.keys() and len(data) == 3
    complete = {}
    for label, panel in data.items():
        opening = prior[label]
        prefix = prefixes[label]
        roster = {int(k): v for k, v in opening["roster"].items()}
        sink = opening["sink"]
        for u, v in opening["opening"].items():
            tape = bytes.fromhex(prefix.get(u, ""))
            assert (
                sum(op >= 3 for op in tape) == v[2]
                and sum(op < 3 for op in tape) == v[3]
            )
        gaps, back, values = past(joined(prefix, []), roster, sink)
        assert [
            back[e] for e in ((35, 53), (52, 50), (33, 79), (16, 138), (7, 161))
        ] == [(18, 84), (35, 54), (52, 54), (33, 80), (16, 140)]
        assert len(gaps) == (147 if label == F["LONG"] else 142)
        assert G["dot"](values[7][81], U["ORIGINAL"][1:7]) == 4167
        assert G["dot"](values[18][42], U["ORIGINAL"][7:]) + 232 == 4172
        assert G["dot"](gaps[-1, 81, 42], U["ORIGINAL"]) == -5
        assert gaps[-1, 81, 42][3] + gaps[-1, 81, 42][10] == 0
        old = trains[label]["train"]["shots"]
        pages = [s["books"] for s in old]
        train = [
            F["R"]["route"](s["grant"][0], s["books"], roster, sink)[0]
            for s in old[:40]
        ]
        for donor, ref in product((33, 52), (7, 33)):
            key = f"21-{donor}-1"
            row, tail = T["extend"](
                panel[key], added[label][f"{donor}/{ref}"], ref, roster, sink
            )
            books = joined(prefix, pages[:40] + row["words"])
            short(row, opening, train + routes[label][key][:2] + tail, books, roster)
        if label == F["LONG"]:
            pages.extend(s["books"] for s in json.loads(fresh))
        last = 65 if label == F["LONG"] else 60
        for n, prices in ((54, COMMON), (last, THIRD if label == F["LONG"] else TWO)):
            before = past(joined(prefix, pages[: 2 * (n - 1)]), roster, sink)[0]
            assert margin(before, prices) > 0
            after = past(joined(prefix, pages[: 2 * n]), roster, sink)[0]
            assert all(after[k] == v for k, v in before.items())
            assert margin(after, prices) < 0
            complete[label, n] = after
        print(
            label,
            len(gaps),
            "prefix comparisons, short controls pass, separate limit",
            last,
        )
    a = complete["3,3,0,0,0", 54]
    b = complete[F["LONG"], 54]
    # The first two comparisons must come from different preparations.
    combo = G["combine"](
        [
            (1, b[-1, 95, 53]),
            (1, a[1, 97, 56]),
            (1, a[1, 174, 143]),
            (2, a[-1, 195, 168]),
            (1, a[1, 214, 189]),
        ]
    )
    assert combo == (0,) * 8 + (-1, 0, 0, -1, 0)
    for label in data:
        if label != F["LONG"]:
            z = complete[label, 60]
            assert (
                G["combine"]([(n, z[k]) for k, n in U["TERMS"].items()])
                == (0, -1) + (0,) * 11
            )
    z = complete[F["LONG"], 65]
    assert (
        G["combine"](
            [
                (2, z[-1, 95, 53]),
                (1, z[1, 97, 56]),
                (1, z[1, 140, 105]),
                (2, z[1, 174, 143]),
                (1, z[-1, 195, 168]),
                (3, z[-1, 226, 203]),
                (2, z[1, 240, 218]),
            ]
        )
        == (0, -2) + (0,) * 11
    )
    print("First common failure on pair 54. Separately pairs 60 and 65.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    R["main"](verify)
