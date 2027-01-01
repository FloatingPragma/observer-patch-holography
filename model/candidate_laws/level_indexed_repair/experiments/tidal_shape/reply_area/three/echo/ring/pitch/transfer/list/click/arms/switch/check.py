"""Test the instruments on retained books. Replay service separately to audit the paid operations."""

from collections import defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "protocol.py"))
OPEN, ROUTES, IDS = K["OPEN"], K["ROUTES"], K["IDS"]
SHA = "512f663628bba032c12267d5c42ff9d002e77197fc869e6c37c9d54f7276e00f"


def reports(pr, books, reader):
    """Transfer the latest partner counts using only signed books and directed ordinals."""
    P = K["P"]
    slots = P["slots"](pr)
    loc = [0] * 8
    history = [[], []]
    memory = [[0, 0] for _ in IDS]
    sent = defaultdict(deque)
    while True:
        old = sum(loc)
        for i, u in enumerate(IDS):
            while loc[i] < len(books[i]):
                x = books[i][loc[i]]
                if x < 3:
                    v = P["NEAR"][i][x]
                    if v != 42:
                        sent[u, v].append(tuple(memory[i]))
                else:
                    q = sent[slots[u][x - 3], u]
                    if not q:
                        break
                    memory[i] = list(map(max, memory[i], q.popleft()))
                    if u in (reader, 19):
                        j = int(u == 19)
                        memory[i][j] += 1
                        history[j].append(memory[i][1 - j])
                loc[i] += 1
        if old == sum(loc):
            break
    assert not any(sent.values()) and loc == list(map(len, books))
    return history


def replay(pr, p, r, books, cuts, m):
    trace = []
    expected, gates = K["simulate"](p, r, pr, trace)
    assert expected == books
    assert [list(trace[t - 1]) for t, _ in gates] == cuts
    thresholds = K["thresholds"](r)
    grants = {u: [] for u in IDS}
    for cut, (_, who) in zip(cuts, gates, strict=True):
        for u in who:
            i = IDS.index(u)
            pos = cut[i]
            grants[u].append(pos)
            before = books[i][:pos]
            assert before[-1] >= 3 and books[i][pos] < 3
            n = thresholds[u].pop(0)
            if u in (8, 23):
                sponsor = {8: 19, 23: 40}[u]
                code = 3 + K["P"]["slots"](pr)[u].index(sponsor)
                assert before.count(code) == n
            else:
                tally = sum(x >= 3 for x in before)
                assert tally >= n
                while before[-1] >= 3:
                    before = before[:-1]
                assert tally - (pos - len(before)) < n
    assert not any(thresholds.values())
    for u in (8, 40):
        assert reports(pr, books, u) == m[str(u)]
    # Service audit. Cut the signed words into pairs of alternating lanes.
    # The observer tests below use local books directly.
    suffix = tuple(
        tuple(w[i:j] for w, i, j in zip(books, trace[t - 2], trace[t], strict=True))
        for t in range(305, 825, 2)
    )
    return grants, suffix


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    data = {}
    for pr, p, r, b, cuts, marks in json.loads(raw):
        books = tuple(bytes.fromhex(w) for w in b)
        key = pr, tuple(p), r
        assert key not in data
        data[key] = (books, cuts, marks)
    assert set(data) == set(product((False, True), OPEN, ROUTES))
    return data


def pattern(rows):
    a, b, c, d = rows
    if a == b == c == d:
        return "="
    if (a, b) == (c, d):
        return "x"
    if (a, b) == (d, c):
        return "y"
    return "!"


def forecast(book):
    """Use only signed direction changes and issue counts at 8 through intake 105."""
    work = []
    for receipt, group in groupby(book, lambda c: c >= 3):
        if receipt:
            continue
        work.append(sum(1 for _ in group))
        if len(work) == 105:
            break
    assert len(work) == 105
    successes = sum(v + w >= 4 for v, w in zip(work[88:104], work[89:105], strict=True))
    return {0: 2, 4: 4}[successes]


def earlier(pr, books, marks):
    # The 106th sponsor receipt at 8 follows all the issues scored up to intake 105.
    # Locate the first direct report at 19 certifying that this receipt has occurred.
    slot = 3 + K["P"]["slots"](pr)[8].index(19)
    cut = [i for i, x in enumerate(books[1]) if x == slot][105]
    credit = sum(x >= 3 for x in books[1][: cut + 1])
    k = next(i for i, x in enumerate(marks["8"][1]) if x >= credit)
    pos = [i for i, x in enumerate(books[0]) if x >= 3][k]
    assert (pos - k) % 3 == 0
    return (pos - k) // 3


def audit(data, pr):
    signatures = {}
    streams = {}
    phases = {}
    leaks = []
    prefixes = []
    witnessed = []
    for r in ROUTES:
        locals_ = []
        for p in OPEN:
            books, cuts, marks = data[pr, p, r]
            grants, streams[p, r] = replay(pr, p, r, books, cuts, marks)
            records = []
            for i, u in enumerate(IDS):
                receipt = marks["8"][(8, 19).index(u)] if u in (8, 19) else None
                records.append((p.count(u), grants[u], books[i], receipt))
            locals_.append(records)
            phase = K["periods"](books, pr)
            phases[p, r] = phase
            assert all(x == phase[len(r)] for x in phase[len(r) :])
            if not r:
                leaks.append(marks["40"][0][:4])
            if r == "F":
                # Identical signed histories to doing nothing up to the first grant.
                base, _, old = data[pr, p, ""]
                prefixes.append([])
                assert cuts[0][:2] == [220, 187]
                assert len(cuts) == 2
                for i, r0 in ((2, "L"), (5, "R")):
                    single, at, _ = data[pr, p, r0]
                    n = at[0][i]
                    assert n == grants[IDS[i]][0] and single[i][:n] == books[i][:n]
                witnessed.append(earlier(pr, books, marks))
                assert phase[-1][2] == forecast(books[1])

                for u, w, v, n in zip(IDS, books, base, cuts[0], strict=True):
                    assert w[:n] == v[:n]
                    prefixes[-1].append((p.count(u), w[:n]))
                    if u in (8, 19):
                        i = (8, 19).index(u)
                        credits = sum(x >= 3 for x in w[:n])
                        assert marks["8"][i][:credits] == old["8"][i][:credits]
        signatures[r] = "".join(map(pattern, zip(*locals_, strict=True)))
    assert "".join(map(pattern, zip(*prefixes, strict=True))) == "==xxyyyy"
    assert witnessed == [108, 106, 107, 106]
    assert tuple(phases[p, "F"][-1][2] for p in OPEN) == (4, 4, 2, 2)
    assert signatures[""] == signatures["H"] == "==xxyyyy"
    assert signatures["L"][:2] == "xx" and signatures["R"][:2] == "yy"
    assert signatures["F"][2] == "x" and signatures["F"][5] == "y"
    assert signatures["F"][:2] == "!!"
    assert leaks == [[0, 0, 0, 2], [0, 0, 2, 2], [0, 0, 2, 2], [0, 0, 0, 1]]
    for p in OPEN:
        for r in ROUTES:
            for j in range(len(r) + 1):
                assert phases[p, r][j] == phases[p, r[:j]][j]
            shifts = [
                s
                for s in range(4)
                if streams[p, ""][:256] == streams[p, r][s : s + 256]
            ]
            if r in ("FB", "BF", "HH", "H", "FF", "BB"):
                assert (
                    shifts
                    == {"FB": [1], "BF": [1], "HH": [2], "H": [3], "FF": [], "BB": []}[
                        r
                    ]
                )
                if r in ("FB", "BF", "HH", "H"):
                    assert phases[p, r][-1] == phases[p, ""][0]
    values = {r: tuple(phases[p, r][-1][0] for p in OPEN) for r in ROUTES}
    assert values[""] == values["H"] == values["FB"] == values["BF"] == (1, 1, 1, 1)
    assert values["L"] == (3, 1, 3, 1)
    assert values["R"] == (1, 0, 0, 1)
    assert values["F"] == (3, 1, 2, 2)
    assert values["FF"] == (1, 1, 2, 3)
    assert len(set(zip(values["F"], values["FF"], strict=True))) == 4
    print("Priority", int(pr), signatures, values)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load()
    for pr in (False, True):
        audit(data, pr)
