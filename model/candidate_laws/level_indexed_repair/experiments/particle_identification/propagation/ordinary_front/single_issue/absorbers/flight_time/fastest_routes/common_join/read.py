"""Check the common join on both priorities, native nonrelations and spacetime controls."""

from collections import Counter, deque
from gzip import open as open_gzip
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
DOOR = run_path(str(HERE.parents[5] / "levels.py"))["door"]
ROUTES = ((158, 155, 138, 229, 252, 255), (158, 155, 148, 243, 252, 255))
BRANCHES = ((138, 229), (148, 243))


def check_books(level):
    with open_gzip(HERE / f"level{level}.json.gz", "rt") as source:
        data = json.load(source)
    join_orders = []
    for reverse in (0, 1):
        books = {}
        issues, receipts = Counter(), Counter()
        for name, blocks in data["rows"][f"both/{reverse}"].items():
            home = int(name)
            outgoing, incoming = data["charts"][name]
            if home == 252 and reverse:
                incoming = incoming[::-1]
            words = []
            for visit, block in blocks:
                for byte in bytes.fromhex(block):
                    mask, op = divmod(byte, 8)
                    assert op < 6
                    if op < 3:
                        transfer = (visit, home, outgoing[op], mask)
                        issues[transfer] += 1
                        words.append(("issue", transfer))
                    else:
                        transfer = (visit, incoming[op - 3], home, mask)
                        receipts[transfer] += 1
                        words.append(("receipt", transfer))
            books[home] = words
        assert issues == receipts
        for route, branch_mask in zip(ROUTES, (3, 5), strict=True):
            transfers = [
                (visit, a, b, mask)
                for visit, (a, b, mask) in enumerate(
                    zip(
                        route[:-1],
                        route[1:],
                        (1, 1, branch_mask, branch_mask, 7),
                        strict=True,
                    ),
                    1,
                )
            ]
            assert all(issues[ticket] == 1 for ticket in transfers)
            for before, after in zip(transfers[:-1], transfers[1:], strict=True):
                journal = books[before[2]]
                assert journal.index(("receipt", before)) < journal.index(
                    ("issue", after)
                )
        assert [kind for kind, _ in books[252]] == [
            "receipt",
            "receipt",
            "issue",
            "issue",
        ]
        join_orders.append(tuple(ticket[1] for _, ticket in books[252][:2]))
        assert books[252][2] == ("issue", (5, 252, 255, 7))
        assert books[255] == [("receipt", (5, 252, 255, 7))]
    assert set(join_orders) == {(229, 243), (243, 229)}
    print(
        f"Level {level}: 252 hears {join_orders}, then 255 reads both branches on receipt 1."
    )


def distances(level, source):
    found = {source: 0}
    queue = deque([source])
    while queue:
        home = queue.popleft()
        if found[home] < 5:
            for k in range(3):
                dest, back = DOOR(level, home, k)
                assert DOOR(level, dest, back) == (home, k)
                if dest not in found:
                    found[dest] = found[home] + 1
                    queue.append(dest)
    return found


def cross_branch_bound():
    for level in range(3, 203):
        d = {i: distances(level, i) for i in (158, *BRANCHES[0], *BRANCHES[1])}
        assert d[158][255] == 5
        for a in BRANCHES[0]:
            for b in BRANCHES[1]:
                assert (
                    min(d[158][i] + d[i][j] + d[j][255] for i, j in ((a, b), (b, a)))
                    == 7
                )


def order(events, circumference=None):
    pairs = set()
    for a, b in permutations(events, 2):
        t, x = events[a]
        s, y = events[b]
        distance = abs(x - y)
        if circumference:
            distance %= circumference
            distance = min(distance, circumference - distance)
        if s - t >= distance:
            pairs.add((a, b))
    return pairs


def controls():
    native = set()
    for chain in ("PUXJQ", "PVYJQ"):
        native.update((a, b) for i, a in enumerate(chain) for b in chain[i + 1 :])
    assert len(native) == 17
    # One null line keeps every signed chain and adds all four cross-branch comparisons.
    null_line = {e: (n, n) for n, e in enumerate("PUVXYJQ")}
    assert order(null_line) == native | {("U", "V"), ("U", "Y"), ("V", "X"), ("X", "Y")}
    # A flat 1+1 plane with J->Q null realizes the complete observed order.
    plane = dict(P=(0, 0), U=(2, -1), V=(2, 1), X=(3, -1), Y=(3, 1), J=(4, 0), Q=(5, 1))
    assert order(plane) == native
    # A later winding null signal can still join the timelike endpoints P,Q.
    assert order(plane, 6) == native
    assert (plane["Q"][1] + plane["Q"][0]) % 6 == 0
    # Remove the observed common join. Antipodes admit two earliest null signals.
    cylinder = dict(P=(0, 0), U=(1, 1), V=(1, -1), X=(2, 2), Y=(2, -2), Q=(5, 5))
    assert order(cylinder, 10) == {pair for pair in native if "J" not in pair}
    assert cylinder["Q"][0] == 5 == min(5, 10 - 5)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (3, 4, 202):
        check_books(level)
    cross_branch_bound()
    controls()
    print(
        "Seventeen signed comparisons, four excluded comparisons, all flat and periodic controls passed."
    )
