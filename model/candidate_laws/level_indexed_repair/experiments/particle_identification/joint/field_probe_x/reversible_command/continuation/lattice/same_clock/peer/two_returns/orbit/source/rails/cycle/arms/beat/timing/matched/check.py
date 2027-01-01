"""Reconstruct every tape and stopped meter. Compare H dates and C3 dates."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "check.py"))
BEAT = T["BEAT"]
stopped = T["stopped"]
DIGEST = "7ff040ece30cbc0564cb3cc229956d1c6531e3e4eeccad5488012835960b2a63"
P, H, C1, M, LEAF = 0, 1, 6, 7, 10
PEERS = (1, 2, 4, 7, 9)
LOADS = {
    "none": (),
    "one": (LEAF,),
    "split": (LEAF, M),
    "two": (LEAF, LEAF),
    "delay": (LEAF, LEAF),
}


def replay(lab, row, n, late, mode):
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in doors] for doors in lab["near"]]
    take = [[ids.index(v) for v in q if v >= 0] for q in lab["priority"]]
    stock, hand = lab["stock"] + [0], lab["hand"][:]
    words = [bytearray() for _ in send]
    clocks = (P,) + (PEERS if mode != "two" else (H,))
    known = [[0] * len(clocks) for _ in send]
    histories = {v: [] for v in clocks}
    lanes = [[u for u in range(11) if ids[u] % 2 == side] for side in (0, 1)]
    work = []
    step = j = 0
    while stock[-1] < 2049 + len(LOADS[mode]):
        paid = set()
        for u in lanes[step % 2]:
            for _ in range(min(3, stock[u] - 1)):
                v = send[u][hand[u]]
                words[u].append(hand[u])
                hand[u] = (hand[u] + 1) % 3
                paid.add((u, v))
                stock[u] -= 1
                stock[v] += 1
        for v in range(11):
            for slot, u in enumerate(take[v]):
                if (u, v) in paid:
                    words[v].append(3 + slot)
                    known[v] = list(map(max, known[v], known[u]))
                    if v in clocks:
                        known[v][clocks.index(v)] = len(histories[v]) + 1
                        histories[v].append(known[v])
        if mode == "two" and j == n:
            if (P, H) in paid:
                assert (LEAF, M) in paid
                assert ((C1, M) in paid) == (lab["side"] == 1)
            if (H, P) in paid:
                assert ((M, C1) in paid) == (not late)
        if (H, P) in paid:
            j += 1
            if j == n - 1 + late:
                assert len(words[LEAF]) == 18 + 6 * (n > 80)
                stock[LEAF] += 1
            if j == n:
                prefix = [bytes(w) for w in words]
                if mode == "none":
                    work = [stopped(i, stock, hand, send, take) for i in range(11)]
            if j == n + int(mode == "delay"):
                for i in LOADS[mode]:
                    stock[i] += 1
                if (mode, late) in (("two", 0), ("delay", 1)):
                    assert len(words[LEAF]) == 20 + 6 * (n > 80)
                    assert words[LEAF][-2:] == bytes(
                        (send[LEAF].index(M), 3 + take[LEAF].index(M))
                    )
        if mode == "two" and (P, H) in paid and j in (n + 1, n + 2):
            work.append(stopped(H, stock, hand, send, take))
        step += 1
        assert step < 5000
    assert stock[:11] == [1] * 11
    assert work == row["work"] and [w.hex() for w in words] == row["words"]
    for i, v in enumerate(clocks[1:], 1):
        assert row[str(v)] == [
            [a[i] for a in histories[P]],
            [a[0] for a in histories[v]],
        ]

    return prefix


def group(row):
    return {"words": row["words"], "front": row["1"]}


def forecast(lab, ticket, j, r, b):
    # A single no-dose job paid by C3 on a separate copy identifies
    # whether M's next return door has advanced.
    (door,) = bytes.fromhex(ticket[str(LEAF)])
    destination = lab["near"][LEAF][door]
    assert destination in (lab["sink"], lab["ids"][M])
    moved = int(destination == lab["sink"])
    mark = r + 1 + b[j % 8] + moved
    return (0, moved, 1 - moved), mark, 1024 + mark - 3 * (j + 1)


def compare(lab, n, rows):
    assert len(rows) == 10
    for mode in LOADS:
        for late in (0, 1):
            prefix = replay(lab, rows[mode + str(late)], n, late, mode)
            if late == 0:
                earlier = prefix
            else:
                # Exactly two additional payments at the cut, out and back.
                for i, (a, b) in enumerate(zip(earlier, prefix, strict=True)):
                    if i in (M, LEAF):
                        assert a[:-2] == b
                        u, v = (i, LEAF if i == M else M)
                        x, y = a[-2:] if i == LEAF else a[-2:][::-1]
                        assert x < 3 and lab["near"][u][x] == lab["ids"][v]
                        assert y >= 3 and lab["priority"][u][y - 3] == lab["ids"][v]
                    else:
                        assert a == b
        if mode == "two":
            continue
        a, b = rows[mode + "0"], rows[mode + "1"]
        assert a["words"][:2] == b["words"][:2] and a["1"] == b["1"]
        assert all(a[str(v)][0] == b[str(v)][0] for v in PEERS)
    a, b = rows["none0"], rows["none1"]
    if lab["side"] == 2:
        assert a["words"] == b["words"]
        assert all(a[str(v)] == b[str(v)] for v in PEERS)

    def available(row):
        return [
            len(bytes.fromhex(w.get(str(i), ""))) for i, w in enumerate(row["work"])
        ]

    jobs = available(a)
    assert len(jobs) == 11 and jobs == available(b)
    assert (jobs[C1], jobs[M], jobs[LEAF]) == (1, 0, 1)
    assert a["work"][LEAF] != b["work"][LEAF]
    assert all(a["work"][u] == b["work"][u] for u in range(10))

    # Same H date, and a separate way to make the challenge with the
    # same local C3 trigger. Both give the same answer at P and H.
    early, late, local = rows["two0"], rows["two1"], rows["delay1"]
    assert early["words"][LEAF] == local["words"][LEAF]
    assert local["words"][:2] == late["words"][:2] and local["1"] == late["1"]
    assert early["words"][P] == late["words"][P]
    reports, work = [], []
    for i, row in enumerate((early, late)):
        paid = group(row)
        marks, (a, b) = BEAT["buyer"](lab, paid, P, 570)
        _, (c, d) = BEAT["buyer"](lab, paid, H, 570)
        ticket = rows["none" + str(i)]["work"][LEAF]
        bits, expected, jobs = forecast(lab, ticket, n, marks[n + 1], b[:8])
        assert c[n - 1 : n + 2] == bits
        assert bits == ((0, 1, 0) if i == 0 else (0, 0, 1))
        assert b == d
        assert marks[n + 2] == expected
        assert marks[n + 2] - marks[n + 1] - 1 - b[n % 8] == 1 - i
        now, later = [len(bytes.fromhex(x["1"])) for x in row["work"]]
        assert now == jobs
        assert later == 1024 + marks[n + 3] - 3 * (n + 2)
        reports.append(marks)
        work.append((now, later))
    assert [i for i, (x, y) in enumerate(zip(*reports, strict=True)) if x != y] == [
        n + 2
    ]
    assert work[0][0] == work[1][0] + 1 and work[0][1] == work[1][1]
    return n, reports[0][n + 2], reports[1][n + 2], *work[0], work[1][0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions.")
    source = T["load"](HERE.parents[1] / "free.json.gz", BEAT["HASH"])
    labs = [r for r in source if r["side"] == r["extension"]]
    cases = T["load"](HERE / "matched.json.gz", DIGEST)
    results = set()
    for lab, panels in zip(labs, cases, strict=True):
        j = 64 + 3 * lab["side"]
        for n, rows in zip((j, j + 21), panels, strict=True):
            results.add(compare(lab, n, rows))
    assert len(labs) == 8 and len(results) == 4
    print("cut, early and late marks, early and common later work, late work")
    print(sorted(results))
    print("16 paired comparisons, 64 paired controls, 416 independent stops")
