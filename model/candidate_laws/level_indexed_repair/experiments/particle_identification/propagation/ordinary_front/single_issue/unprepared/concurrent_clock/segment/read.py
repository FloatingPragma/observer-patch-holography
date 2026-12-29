"""Date both ends of each original and pilot payment, including the source hand control."""

from collections import Counter, defaultdict, deque
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
S, D = 1582, 3432


def min_depth(rows, start, end, blocked):
    dist = {start: 0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        if u == end:
            return dist[u]
        for v in rows[u]:
            if v in rows and v not in blocked and v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    raise ValueError("Route disconnected.")


def paths_for(label, path, pilot):
    if label == "blank":
        return []
    if label == "natural":
        return [path]
    if label == "science-off":
        return [pilot]
    if label == "fund-off":
        return [path[:2] + pilot]
    if label == "stop-pilot":
        return [path, pilot[:2]]
    if label == "stop-science":
        return [path[:4], pilot]
    return [path, pilot]


def read_arm(label, row, path, rows, address, original):
    pilot = row["pilot"]
    books = {int(u): entry for u, entry in row["books"].items()}
    local = OLD["decode"](row)  # matches both paid words' complete marks
    assert row["reverse"] == label.endswith("reverse")
    late = label.startswith("late")
    assert len(pilot) == (21 if late else 27)
    assert pilot[:2] == [S, 1459 if late else 1689] and pilot[-2:] == [3251,D]
    assert len(set(pilot)) == len(pilot)
    assert not (set(path[2:-1]) & set(pilot[1:-1]))
    assert not (set(path[:2]) & set(pilot[1:-1])) or late
    expected_changes = {(a, c, d): (old, new) for a,c,d,old,new in row["changes"]}
    assert len(expected_changes) == len(row["changes"]) == (10 if late else 16 + int(label != "natural"))
    assert all(u in pilot[:-1] for u, _, _ in expected_changes)
    assert row["funds"] == (None if label in ("natural","blank","fund-off") else
                            [803,806] if late else [802,805])
    parked = {D}
    if label in ("blank","science-off"):
        parked.add(1340)
    if label == "stop-pilot":
        parked.add(1689)
    if label == "stop-science":
        parked.add(1711)
    assert set(row["parking"]) == parked and len(row["parking"]) == len(parked)
    # Check every participant's legal stock/hand history through the stop.
    actual = Counter()
    trace = defaultdict(list)
    for u, book in books.items():
        assert book["address"] == address[u] and book["doors"] == rows[u]
        assert book["openingStock"] == 1 + int(u == 1340)
        hand = book["openingHand"]
        stock = book["openingStock"] - int(u in parked)
        c, d = book["credit"], book["issue"]
        priority = sorted(v for v in rows[u] if v in rows)
        priority += [-1] * (3-len(priority))
        assert book["priority"] == (priority[::-1] if u == D and row["reverse"] else priority)
        words = bytes.fromhex(book["words"])
        for index in range(len(words)+1):
            if (u, c, d) in expected_changes:
                old, hand2 = expected_changes.pop((u, c, d))
                assert hand == old and hand2 != hand
                hand = hand2
            if u == S and row["funds"] == [c,d]:
                stock += 1
            if index == len(words):
                break
            word = words[index]
            k = word & 7
            if k < 3:
                v = rows[u][k]
                assert stock > 1 and hand == k
                stock -= 1
                hand = (k + 1) % 3
                d += 1
                actual[u,v] += 1
                trace[u].append(("out", v, c, d, word))
            else:
                v = book["priority"][k-3]
                stock += 1
                c += 1
                trace[u].append(("in", v, c, d, word))
        assert stock == book["closingStock"]
    assert not expected_changes
    expected = Counter(edge for route in paths_for(label, path, pilot) for edge in pairwise(route))
    assert actual == expected
    skies = OLD["arrivals"](local, D)
    full = label in ("both","reverse","late","late-reverse")
    expected_doors = [3249,3251] if full else (
        [] if label == "blank" else
        [3249] if label in ("natural","stop-pilot") else [3251])
    assert skies == [(v, 1380+i) for i,v in enumerate(expected_doors)]
    assert not OLD["paying"](local, D)
    assert row["settled"] == (not full)
    early_funded = label in ("both", "reverse", "stop-pilot", "stop-science", "science-off")
    if early_funded:
        assert trace[S][0][:4] == ("out", 1689, 802, 806)
    if full or label in ("natural", "stop-pilot"):
        for (u,v), ticket in zip(pairwise(path), original, strict=True):
            debit = ticket[4] + int(u == S and early_funded)
            assert any(t[0:2] == ("out", v) and t[3:] == (debit, ticket[2]) for t in trace[u])
            assert any(t[:3] == ("in", u, ticket[5]) and t[4] >> 3 == ticket[3] >> 3 for t in trace[v])
    if label in ("both", "reverse"):
        assert [t[:4] for t in trace[S]] == [("out",1689,802,806),("in",1459,803,806),("out",1711,803,807)]
    if late:
        assert [t[:4] for t in trace[S]] == [("in",1459,803,805),("out",1711,803,806),("out",1459,803,807)]
    return books[D]["words"]


def main():
    data = OLD["load"](HERE / "books.json.gz")
    path, arms = data["path"], data["arms"]
    names, rows, _, _ = run_path(str(HERE.parents[5] / "families/face_returns/bounded_charge/profile.py"))["study"]()
    address = {u: str(2*names[u//2] + u%2) for u in rows}
    original = OLD["load"](HERE.parents[1] / "seeds202.json.gz")["1480"]["lastWalk"][329:349]
    assert [address[u] for u in path] == [t[0] for t in original] + [original[-1][1]]
    assert path[:4] == [1340,1459,S,1711] and path[-2:] == [3249,D] and len(path) == 21
    assert min_depth(rows,S,D,set()) == 18
    assert 2 + min_depth(rows,1689,3251,set(path)) == 26
    assert set(arms) == {"both","reverse","natural","blank","fund-off","science-off",
                         "stop-pilot","stop-science","late","late-reverse"}
    words = {label: read_arm(label,row,path,rows,address,original) for label,row in arms.items()}
    assert words["both"] == words["late"] and words["reverse"] == words["late-reverse"]
    print("Earlier pilot: 1582 issue 806 at credit 802; natural arrival credit 803; natural issue 807.")
    print("3432 receives original at 1380 and pilot at 1381, both intake priorities. 18 contacts inside 26.")
    print("Later 20-contact pilot: source order reverses; exactly the same receiver words.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
