"""Read four bilateral tickets and withhold the final report at 3."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "check_follow.py"))
B = A["B"]
load = B["Z"]["load"]
RECORDS = "928c45e8a30313cf3146a5014a2af5a544b576b6de8091b098043b592f5a751d"
PHASES = "ad165e13f7cb82e629aeada72ccc698d5f7f3ec44e089f0dea45dab2ffd4f754"
CHANGE = "196060ccb1769b3316135302560d664228a7f328a31c8b9866461b9aa3bf2203"
LATER = "9bc98daa7cc2c52df32b3937b54a22abe9195e1839c8036b457c118d4ce1c30e"
STOPS = {"early": 7, "inside": 8, "later": 10, "tie": 12, "after": 13}
ORDERS = {
    "12": (75, 78, 79, 80),
    "inside": (79, 78, 81, 80),
    "tie": (79, 78, 80, 81),
    "after": (81, 78, 79, 80),
}


def archive(name, digest):
    return load("rotation/overlap/" + name + ".json.gz", digest)


def tickets(books, roster, sink):
    """Use the starting cleared book as ordinal zero for suffixes."""
    send, receive = {}, {}
    for h, word in books.items():
        u = int(h)
        tally = Counter()
        for i, op in enumerate(bytes.fromhex(word)):
            assert op < 6
            v = roster[h][op >= 3][op % 3]
            tally[op] += 1
            if v == sink:
                assert op < 3
                continue
            key = (u, v, tally[op]) if op < 3 else (v, u, tally[op])
            log = send if op < 3 else receive
            assert key not in log
            log[key] = i
    assert send.keys() == receive.keys()
    return send, receive


def matched(books, source, index, target, other, ordinal):
    issue = books[str(source)][index]
    payment = books[str(target)][other]
    assert issue["kind"] == "debit" and payment["kind"] == "credit"
    assert issue["peer"] == payment["owner"] and issue["owner"] == payment["peer"]
    assert issue["contact"] == payment["contact"] and issue["contact"][-1] == ordinal


def edge_check(rows):
    for name, order in ORDERS.items():
        local = rows[name][2]
        b, c, f, g = order
        matched(local, 8, 113 if name == "after" else 112, 21, b, 19)
        matched(local, 21, c, 38, 73, 13)
        matched(local, 38, 76, 21, f, 13)
        matched(local, 21, g, 8, 112 if name == "after" else 113, 14)
        # Positive and negative signs of (C-B)+(G-F) in 21's own book.
        assert (b < c < f < g) == (name == "12")
        assert (c < b < g < f) == (name == "inside")
    single, mixed = rows["12"], rows["inside"]
    for key, stop in (("8/21", 113), ("38/21", 76)):
        h = key.split("/")[0]
        for n in [single, mixed]:
            assert n[2][h][stop]["version"] == stop
        assert single[2][h][: stop + 1] == mixed[2][h][: stop + 1]
        assert single[3][key][0][: stop + 1] == mixed[3][key][0][: stop + 1]
    for k, first, last, expected in (
        ("8/21", 55, 57, [37, 37, 40]),
        ("38/21", 37, 38, [39, 39]),
    ):
        for n in [single, mixed]:
            notices = [
                e["latestForeignCredit"] for e in n[3][k][0] if e["kind"] == "credit"
            ]
            assert notices[first - 1 : last] == expected
    for i, h in enumerate((8, 3)):
        stop = 57 if h == 8 else 97
        equal = [
            B["through"](rows[k][3]["8/3"][i], stop) for k in ("12", "36", "inside")
        ]
        assert equal[0] == equal[1] == equal[2]
    assert rows["36"][3]["8/21"][1][:81] == mixed[3]["8/21"][1][:81]
    # Matching initial and final legs of 3's second gap. The differing
    # receipt positions at 21 are checked by directed ticket above.
    for h, n in [("3", 5), ("8", 6), ("19", 2)]:
        assert single[1][h][: 2 * n] == mixed[1][h][: 2 * n]
    assert single[1]["21"].startswith("030004010502")
    assert mixed[1]["21"].startswith("04000401030205")


def trace(path, words, link, begin, end):
    """Check that each intervening receipt directly funds the next issue."""
    send, receive = link
    ordinals = Counter(zip(path[:begin], path[1 : begin + 1]))
    prev = None
    for i in range(begin, end):
        u, v = path[i : i + 2]
        ordinals[u, v] += 1
        key = (u, v, ordinals[u, v])
        if prev is not None:
            assert send[key] == prev + 1
            assert bytes.fromhex(words[str(u)])[prev] >= 3
        prev = receive[key]
    return prev


def controls(rows, roster, sink):
    blank = rows["blank"]
    assert blank[1:] == rows["36"][1:]
    single, mixed = rows["12"], rows["inside"]
    for name, row in rows.items():
        expected = (
            [12] if name == "12" else [36] if name in ("blank", "36") else [36, 12]
        )
        assert [k for k, _ in row[4]] == expected
    ro = {int(k): v for k, v in roster.items()}
    path = A["contacts"](single[1], ro, 12, sink)
    assert path[13:18] == [3, 8, 19, 8, 21] and path[41:44] == [21, 8, 3]
    assert path[17:21] == [21, 36, 21, 38] and path[40:42] == [38, 21]
    assert len(path[19:41]) == 22
    # Verify the entire interior through the final issue, including past
    # contacts. Only the order on 21 itself changes around this excursion.
    for name in ["12", "early", "inside", "later", "tie", "after"]:
        w = rows[name][1]
        link = tickets(w, roster, sink)
        last = trace(path, w, link, 19, 41)
        assert (
            last
            == (
                {"12": 4, "early": 6, "inside": 6, "later": 6, "tie": 5, "after": 4}[
                    name
                ]
            )
        )
        for u in set(path[20:41]):
            i = max(j for j in range(20, 41) if path[j] == u)
            v = path[i + 1]
            n = sum((a, b) == (u, v) for a, b in zip(path[: i + 1], path[1 : i + 2]))
            end = 2 * (link[0][u, v, n] + 1)
            assert w[str(u)][:end] == single[1][str(u)][:end]
    assert mixed[1]["21"][:16] == rows["later"][1]["21"][:16]
    assert rows["early"][1]["10"][:10] == single[1]["10"][:10]
    for n in ("12", "inside"):
        w = rows[n][1]
        send, receive = tickets(w, roster, sink)
        assert trace(path, w, (send, receive), 3, 13) == 2
        assert trace(path, w, (send, receive), 14, 16) == 2
        for u in set(path[4:13]):
            end = 4 * path[4:13].count(u)
            assert w[str(u)][:end] == single[1][str(u)][:end]
        assert trace(path, w, (send, receive), 13, 17) == (0 if n == "12" else 4)
        assert trace(path, w, (send, receive), 41, 43) == 4
        assert (send[21, 38, 1], receive[38, 21, 1]) == (
            (3, 4) if n == "12" else (3, 6)
        )
    edge_check(rows)


def latest(words, links, initial, source):
    """Propagate the largest source credit on every causal path."""
    from graphlib import TopologicalSorter

    send, recv = links
    before = {}
    for u, s in words.items():
        for i in range(len(s)):
            before[u, i] = [(u, i - 1)] if i else []
    for key, i in send.items():
        u, v, _ = key
        before[v, recv[key]].append((u, i))
    top = {}
    n = initial.get(source, 0)
    for e in TopologicalSorter(before).static_order():
        u, i = e
        top[e] = max([initial.get(u, 0), *(top[k] for k in before[e])])
        if u == source and words[u][i] >= 3:
            n += 1
            top[e] = n
    return top


def anchor(prefix, roster, sink):
    words = {int(h): bytes.fromhex(s) for h, s in prefix.items()}
    links = tickets(prefix, roster, sink)
    start = {}
    for source in [21, 38]:
        t = latest(words, links, {}, source)
        start[source] = {h: t[h, len(s) - 1] for h, s in words.items() if s}
    assert start[21][21] == 37 and start[38][38] == 36
    return start


def all_paths(w, links, start, r):
    words = {int(h): bytes.fromhex(s) for h, s in w.items()}
    for source, receivers in [(21, [8]), (38, [3, 21])]:
        t = latest(words, links, start[source], source)
        for h in receivers:
            marks = [t[h, i] for i, o in enumerate(words[h]) if o >= 3]
            key, side = {
                (21, 8): ("8/21", 0),
                (38, 3): ("38/3", 1),
                (38, 21): ("38/21", 1),
            }[source, h]
            assert marks == r[key][side]


def predicted(words, reports, links):
    # Select the ticket by the third new receipt at 3. Read no report at 3.
    send, receive = links
    orig = bytes.fromhex(words["3"])
    target = [i for i, t in enumerate(orig) if t >= 3][2]
    if orig[target] != 4:
        return None
    key = (8, 3, orig[: target + 1].count(4))
    assert receive[key] == target
    i = send[key]
    paid = bytes.fromhex(words["8"])[:i]
    assert sum(t >= 3 for t in paid) == 3
    k = reports["8/21"][0][2]
    assert k in (40, 41)
    via = reports["38/21"][1][k - 38]
    mark = reports["8/23"][0][2]
    first = {53: 35, 54: 37, 56: 38}.get(mark)
    return mark, first, via, paid[-1] >= 3


def check():
    main = archive("records", RECORDS)
    phases = archive("phases", PHASES)
    change = archive("test", CHANGE)
    later = archive("later", LATER)
    menu = load("rotation/launches.json.gz", B["BROAD"])
    source = B["F"]["PRIOR"]
    panels = source["load"]("books.json.gz", source["DIGEST"])
    donors = set(A["A"]["menu"]()[1]) - {12}
    assert set(main) == set(B["LABELS"])
    assert phases.keys() == change.keys() == later.keys() == set(B["LABELS"][:2])
    for label, (roster, rows) in main.items():
        sink = panels[label]["sink"]
        for k in ("12", "36"):
            assert rows[k][1] == menu[label][3][k][0]
        if label == B["F"]["LONG"]:
            assert not rows["12"][1].get("21")
            continue
        controls(rows, roster, sink)
        before = anchor(
            load("gateway_prefix.json.gz", B["PREFIX"])[label],
            panels[label]["roster"],
            sink,
        )
        originals = phases[label][1]
        for n, i in STOPS.items():
            assert rows[n][:2] == originals[str(i)][:2]
        for n, k in (("12", "-2"), ("36", "-1")):
            assert rows[n][1] == originals[k][1]
        for data, stop in [(phases, None), (change, 8), (later, 10)]:
            ro, shots = data[label]
            assert set(map(int, shots)) == (
                set(range(-2, 39)) if stop is None else donors
            )
            tallies = Counter()
            wrong = set()
            for key, (cut, w, r) in shots.items():
                k = int(key)
                if k < 0:
                    continue
                at = k if stop is None else stop
                assert cut == originals[str(at)][0]
                assert all(
                    w[h].startswith(s) and rows["36"][1][h].startswith(s)
                    for h, s in cut.items()
                )
                assert sum(o < 3 for s in cut.values() for o in bytes.fromhex(s)) == at
                links = tickets(w, ro, sink)
                all_paths(w, links, before, r)
                pred = predicted(w, r, links)
                if pred is None:
                    assert stop is not None and k == 8
                    # Control. Forcing the comparison across another payer fails.
                    payer = [
                        ro["3"][1][o - 3] for o in bytes.fromhex(w["3"]) if o >= 3
                    ][2]
                    assert payer == (10 if stop == 8 else 0)
                    assert r["38/21"][1][r["8/21"][0][2] - 38] == 35
                    assert r["38/3"][1][2] == 37
                    tallies["outside"] += 1
                    continue
                mark, first, via, immediate = pred
                actual = r["38/3"][1][2]
                assert via == actual
                tallies["matches"] += 1
                tallies["immediate"] += immediate
                if stop is None:
                    payer = [
                        ro["8"][1][t - 3] for t in bytes.fromhex(w["8"]) if t >= 3
                    ][2]
                    assert (payer != 21) == (15 <= k <= 24)
                    assert mark == (53 if k <= 10 else 56 if k <= 28 else 54)
                    assert (mark == 56) == (links[1][38, 21, 1] < links[0][21, 8, 1])
                if first is None:
                    assert k == 23 and mark == 55
                    tallies["unknown"] += 1
                elif first != actual:
                    assert (mark, first, actual) == (54, 37, 38)
                    wrong.add(k)
                else:
                    tallies["first"] += 1
            assert wrong == (set() if stop is None else {59, 61, 86, 119})
            assert tallies["matches"] == (39 if stop is None else 31)
            assert tallies["first"] == (39 if stop is None else 26)
            assert tallies["immediate"] == {None: 31, 8: 23, 10: 27}[stop]
            if stop is not None:
                for d, answer in [("38", 37), ("119", 38)]:
                    _, w, r = shots[d]
                    assert bytes.fromhex(w["8"]) == bytes([5, 0, 4, 1, 3, 2])
                    assert r["8/23"][0] == [53, 53, 54] and r["8/21"][0] == [40, 40, 41]
                    assert r["38/3"][1][1:3] == [answer, answer]
                assert tallies["unknown"] == tallies["outside"] == 1
            print(label, stop, tallies)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
