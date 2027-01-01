"""Use the phase and the work alignment to predict the travel of a mark."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
DIGEST = "4a3227dd4251c7ffd7e029cf7cb5ab21b3cf03c437e2bd9b8cfc12912b837efb"


def deliver(lab, row, outer):
    # Match directed contacts in order. The latest dates travel only
    # through messages the recipient has already entered.
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in line] for line in lab["near"]]
    take = [[ids.index(v) for v in line if v >= 0] for line in lab["priority"]]
    books = [deque(bytes.fromhex(w)) for w in row["words"]]
    known = [[0, 0] for _ in books]
    fronts = [[], []]
    queue = defaultdict(deque)
    while any(books):
        progress = False
        for u, tape in enumerate(books):
            while tape:
                x = tape[0]
                if x < 3:
                    v = send[u][x]
                    if v != 10:
                        queue[u, v].append(tuple(known[u]))
                else:
                    v = take[u][x - 3]
                    if not queue[v, u]:
                        break
                    marks = queue[v, u].popleft()
                    for i in (0, 1):
                        known[u][i] = max(known[u][i], marks[i])
                    if u in (0, outer):
                        k = int(u == outer)
                        fronts[k].append(known[u][1 - k])
                        known[u][k] = len(fronts[k])
                progress = True
                tape.popleft()
        assert progress
    assert not any(queue.values())
    return fronts


def observed(lab, row, pair):
    # Read P's credit at each launch and the first mention of each new
    # outer date. Check which P mark that outer receipt carried.
    door = lab["near"][0].index(lab["ids"][1])
    slot = 3 + lab["priority"][0].index(lab["ids"][1])
    before = {}
    previous = credit = j = 0
    reports = {}
    for x in bytes.fromhex(row["words"][0]):
        if x == door:
            j += 1
            before[j] = credit
        if x < 3:
            continue
        credit += 1
        stamp = pair[0][credit - 1]
        if stamp != previous and 213 <= j <= 276:
            assert x == slot and j not in reports
            launch = pair[1][stamp - 1]
            (sent,) = [k for k, v in before.items() if v == launch]
            reports[j] = (sent, credit - launch, stamp)
        previous = stamp
    assert len(reports) == 8 and len(before) >= 276
    assert all(
        y == x + 3
        for x, y in zip(
            [v[2] for v in reports.values()], [v[2] for v in reports.values()][1:]
        )
    )
    return {j: (k, n) for j, (k, n, _) in reports.items()}


def forecast(lab, bits, a, b, side):
    # The first of two replies two apart has a fixed position relative
    # to the return via the outer station. Repeat the earlier A,B words.
    (pos,) = [i for i in range(8) if bits[i] and bits[(i + 2) % 8]]
    residue = (pos + (3 if side == 1 else 1)) % 8
    _, h, A, _, B = lab["ids"][:5]
    order = lab["priority"][0]
    result = {}
    for j in range(213 + residue, 277, 8):
        ticks = 3
        for ref, peer in [(a, A), (b, B)]:
            for k in range(j - 2, j + 1):
                if k < j or order.index(peer) < order.index(h):
                    ticks += ref[(k - 165) % 8]
        result[j] = (j - 2, ticks)
    return result


def check():
    raw = decompress((HERE / "echoes.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    tally = Counter()
    for (lab, rows), archive in zip(R["panels"]("books"), json.loads(raw), strict=True):
        assert len(archive) == 16
        for row in rows:
            if row["q"] != 342 or row["selector"] == "none":
                continue
            marks, (a, b) = R["observe"](lab, row)
            side = 1 if b[2] else 2
            event, _, words = R["predict"](marks[:205], a[:172], row["selector"])
            assert event == 149
            pairs = archive[row["selector"] + str(row["d"])]
            for u, w, pair in zip((7, 9), words, pairs, strict=True):
                answers = [
                    forecast(lab, w, a[164:172], b[164:172], s)
                    for s in (side, 3 - side)
                ]
                assert deliver(lab, row, u) == pair
                real = observed(lab, row, pair)
                assert answers[0] == real and real.keys().isdisjoint(answers[1])
                tally.update(v[1] for v in real.values())
    assert tally.total() == 1024
    assert tally == {4: 248, 5: 776}
    print("P receipt durations", sorted(tally.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
