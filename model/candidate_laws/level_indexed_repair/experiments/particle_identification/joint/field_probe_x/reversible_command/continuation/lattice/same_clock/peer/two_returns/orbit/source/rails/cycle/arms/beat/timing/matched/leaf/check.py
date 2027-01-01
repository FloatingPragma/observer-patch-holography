"""Follow C3's word, verify native records, then compare the paired readings."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MATCH = run_path(str(HERE.parent / "check.py"))
BEAT, stopped = MATCH["BEAT"], MATCH["stopped"]
DIGEST = "c440a4531f798c499d463ddc2b872d54c411edb732169322878f158ce4baf020"
P, H, C1, M, END = 0, 1, 6, 7, 10


def replay(lab, n, i, split, mode, archive):
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in doors] for doors in lab["near"]]
    take = [[ids.index(v) for v in q if v >= 0] for q in lab["priority"]]
    stock, hand = lab["stock"] + [0], lab["hand"][:]
    tape = [bytearray() for _ in send]
    clocks = (P, H) if mode == "two" else (P, 1, 2, 4, 7, 9)
    known = [[0] * len(clocks) for _ in send]
    history = {u: [] for u in clocks}
    lanes = [[u for u in range(11) if ids[u] % 2 == v] for v in (0, 1)]
    # Independent local version numbers. The preparation entries are issues.
    size = 5 - lab["side"]
    payments = [1] * size if split else [1] * (size - 2) + [2]
    schedule = dict(enumerate(payments, 2 * i))
    probe = 2 * i + size + 1
    if mode != "none":
        schedule[probe + 2 * (mode == "wait")] = 1 if mode == "one" else 2
    total = 2048 + sum(schedule.values())
    log, stops = [], []
    j = step = 0
    while stock[-1] < total:
        paid = set()
        for u in lanes[step % 2]:
            for _ in range(min(3, stock[u] - 1)):
                d = hand[u]
                v = send[u][d]
                tape[u].append(d)
                hand[u] = (d + 1) % 3
                stock[u] -= 1
                stock[v] += 1
                paid.add((u, v))
        for v in lanes[1 - step % 2]:
            for slot, u in enumerate(take[v]):
                if (u, v) in paid:
                    tape[v].append(slot + 3)
                    known[v] = list(map(max, known[u], known[v]))
                    if v in clocks:
                        known[v][clocks.index(v)] = len(history[v]) + 1
                        history[v].append(known[v])
        if (H, P) in paid:
            j += 1
            # On the second run the old first dates are still in the free prefix.
            if i > 9:
                last, following = (60, 68) if lab["side"] == 1 else (64, 72)
                if j == last:
                    assert (M, END) in paid and len(tape[END]) == 17
                if last < j < following:
                    assert len(tape[END]) == 18 and not log
                if j == following:
                    assert (M, END) in paid and len(tape[END]) == 19 and not log
            if j == n:
                prefix = [bytes(t) for t in tape]
                if mode == "none":
                    stops = [stopped(u, stock, hand, send, take) for u in range(11)]
        if mode == "two" and (P, H) in paid and j in (n + 1, n + 2):
            stops.append(stopped(H, stock, hand, send, take))
        version = len(tape[END])
        if version in schedule:
            if version < probe:
                assert tape[END][-1] < 3
            else:
                assert (M, END) in paid
                if mode != "wait":
                    assert j == n + split
            units = schedule.pop(version)
            stock[END] += units
            log.append([version, units])
        step += 1
        assert step < 4000
    assert not schedule and stock[:11] == [1] * 11
    words = [t.hex() for t in tape]
    reports = [
        [[x[k] for x in history[P]], [x[0] for x in history[u]]]
        for k, u in enumerate(clocks[1:], 1)
    ]
    raw = json.dumps(
        [words, reports, stops], sort_keys=True, separators=(",", ":")
    ).encode()
    group = {"words": words, "front": reports[0]}
    dates, (_, b) = BEAT["buyer"](lab, group, P, 570)
    _, (c, d) = BEAT["buyer"](lab, group, H, 570)
    assert b == d
    jobs = [
        len(bytes.fromhex(w.get(str(u if mode == "none" else H), "")))
        for u, w in enumerate(stops)
    ]
    assert archive == [
        log,
        list(dates[n + 1 : n + 4]),
        list(c[n - 1 : n + 2]),
        jobs,
        sha256(raw).hexdigest(),
    ]
    return words, reports, prefix, stops, dates, b, c, jobs


def compare(lab, rows, k):
    i, n = (3 + 3 * k, 22 + 21 * k) if lab["side"] == 1 else (1 + 3 * k, 12 + 21 * k)
    assert len(rows) == 8
    for mode in ("none", "one", "wait", "two"):
        a, b = [replay(lab, n, i, r, mode, rows[mode + str(r)]) for r in range(2)]
        for u, (x, y) in enumerate(zip(a[2], b[2], strict=True)):
            if u in (M, END):
                assert x[:-2] == y
                v = M if u == END else END
                issue, receipt = x[-2:] if u == END else x[-2:][::-1]
                assert issue < 3 <= receipt
                assert (
                    lab["near"][u][issue]
                    == lab["priority"][u][receipt - 3]
                    == lab["ids"][v]
                )
            else:
                assert x == y
        assert a[0][END] == b[0][END]
        if mode == "none":
            assert a[7] == b[7]
            assert [a[7][u] for u in (C1, M, END)] == [1, 0, 1]
            assert a[3][:END] == b[3][:END]
            tickets = [a[3][END], b[3][END]]
        if mode != "two":
            assert a[0][:2] == b[0][:2] and a[1][0] == b[1][0]
            assert all(x[0] == y[0] for x, y in zip(a[1], b[1], strict=True))
            if lab["side"] == 2:
                assert a[:2] == b[:2]
            else:
                assert a[0][M] != b[0][M]
    assert a[0][P] == b[0][P]
    assert [t for t, (x, y) in enumerate(zip(a[4], b[4], strict=True)) if x != y] == [
        n + 2
    ]
    for r, (_, _, _, _, dates, background, c, jobs) in enumerate((a, b)):
        bits, mark, bill = MATCH["forecast"](
            lab, tickets[r], n, dates[n + 1], background[:8]
        )
        assert c[n - 1 : n + 2] == bits == (0, 1 - r, r)
        assert dates[n + 2] == mark and jobs == [
            bill,
            1024 + dates[n + 3] - 3 * (n + 2),
        ]
        assert dates[n + 2] - dates[n + 1] - 1 - background[n % 8] == 1 - r
    return n, a[4][n + 2], b[4][n + 2], a[7][0], b[7][0], b[7][1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions.")
    load = MATCH["T"]["load"]
    labs = load(HERE.parents[2] / "free.json.gz", BEAT["HASH"])
    cases = load(HERE / "leaf.json.gz", DIGEST)
    results = set()
    labs = [r for r in labs if r["side"] == r["extension"]]
    for lab, panels in zip(labs, cases, strict=True):
        for k, rows in zip((2, 3), panels, strict=True):
            results.add(compare(lab, rows, k))
    assert len(labs) == 8 and len(results) == 4
    print("H cut, direct marks, jobs, common later jobs")
    print(sorted(results))
    print("16 paired tests and 48 paired controls, 416 stopped copies")
