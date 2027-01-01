"""Match the next jobs and all receipt phases, including the exterior homes."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "check.py"))
PATCH = C["PATCH"]
INNER = C["INSIDE"]
ROSTER = C["ROSTER"]
ORDER = json.loads((HERE / "order.json").read_text())
DIGEST = "6b421fe806f650658090a251edb6ce5b5e58bd993cb1150ee0fee26c47a51d8b"


def construction():
    x = Counter(dict(zip(PATCH, ORDER["x"], strict=True)))
    assert sum(x.values()) == 1 and all(type(v) is int for v in x.values())
    g = Counter()
    for v, c in x.items():
        g[v] += 9 * c
        for u in ROSTER[str(v)]["doors"]:
            g[u] -= 3 * c
    assert {i: g[i] for i in INNER if g[i]} == {2: 3}
    g[2] -= 3
    assert (+g).total() == 402 and (-g).total() == 405
    return x, +g, -g


def support(roster):
    # A home with zero issue contrast and zero grant contrast must receive
    # equal totals. One remaining possible sender forces its own contrast to zero.
    from collections import defaultdict

    possible = set(map(int, roster))
    senders = defaultdict(set)
    for u in possible:
        for v in roster[str(u)]["doors"]:
            senders[v].add(u)
    inner = set(PATCH)
    aperture = inner | {v for u in inner for v in roster[str(u)]["doors"]}
    assert len(aperture) == 94
    for size in (55, 45, 48, 54, 51, 47, 40, 26, 14, 6):
        new = set()
        for v, neighbors in senders.items():
            if v in possible or v in aperture:
                continue
            left = neighbors & possible
            if len(left) == 1:
                new.update(left)
        assert len(new) == size
        possible -= new
    assert possible == inner


def bounds():
    # The odd selector has support in the 47 measured interior homes.
    z = Counter(dict(zip(INNER, ORDER["odd"], strict=True)))
    assert z[2] == 1 and set(z.values()) == {0, 1}
    for v in PATCH:
        assert (3 * z[v] - sum(z[u] for u in ROSTER[str(v)]["doors"])) % 2 == 1
    # Outside the patch, turn differences are zero by the support hypothesis.
    unresolved = set(PATCH)
    stations = unresolved | {w for v in PATCH for w in ROSTER[str(v)]["doors"]}
    for expected in (16, 13, 15, 12, 8, 3, 1):
        new = set()
        for v in stations - unresolved:
            neighbors = set(ROSTER[str(v)]["doors"]) & unresolved
            if len(neighbors) == 1:
                new.update(neighbors)
        assert len(new) == expected
        unresolved -= new
    assert not unresolved


def acquire(width, reverse):
    import numpy as np

    lab = run_path(str(C["HERE"].parent / "acquire.py"))["SHELL"]
    rig = lab["prepare"](width)
    from continuation import advance_reserved, reserve

    mesh = rig["mesh"]
    loc = rig["loc"]
    roster = {}

    def record(before, after):
        old = before.debit + before.credit
        new = after.debit + after.credit
        assert after.settled and after.stock[mesh.sink] == before.stock[mesh.sink]
        assert new[mesh.sink] == old[mesh.sink]
        words = {}
        for j in np.flatnonzero(new > old):
            i = int(j)
            u = 2 * mesh.names[i // 2] + i % 2
            incoming = [
                2 * mesh.names[int(k) // 2] + int(k) % 2
                for k in mesh.priority[i]
                if k >= 0
            ]
            roster[str(u)] = {
                "incoming": incoming,
                "doors": list(lab["RIG"]["chart"](u)),
            }
            words[str(u)] = after.words(i)[int(old[i]) : int(new[i])].tobytes().hex()
        return words

    def buy(bank, order):
        tickets = [loc(v) for v in order]
        end = reserve(bank, tickets)
        advance_reserved(end, tickets, reverse=reverse)
        return end, record(bank, end)

    cases = {}
    assert mesh.bea == loc(7) and loc(0) == 0
    marks = {}

    def trace(bank):
        return [
            bank.front[i, : int(bank.credit[loc(u)])].tolist()
            for i, u in enumerate((0, 7))
        ]

    _, left, right = construction()
    for arm, order in (("paid", left), ("blank", right)):
        bank, formation = rig["source_bank"]([2, 2, 2] if arm == "paid" else [])
        assert formation == C["PANEL"]["cases"][arm]["formation"]
        done, words = buy(bank, sorted(order.elements()))
        cases[arm] = [words]
        marks[arm] = [trace(done)]
        for caller in (2, 25):
            end, tickets = buy(done, [caller])
            cases[arm].append(tickets)
            marks[arm].append(
                [m[len(m0) :] for m, m0 in zip(trace(end), trace(done), strict=True)]
            )
    return {"roster": roster, "cases": cases, "marks": marks}


def repeat():
    out = {}
    for width in (14, 18):
        data = acquire(width, False)
        assert data == acquire(width, True)
        out[str(width)] = data
    return json.dumps(out, separators=(",", ":"), sort_keys=True).encode()


def witness(roster, words, pair=(0, 7), last=None):
    # Match by ordinal then reconstruct both running marks from the paid words.
    from collections import defaultdict, deque

    queues = defaultdict(deque)
    position = Counter()
    histories = {int(u): bytes.fromhex(w) for u, w in words.items()}
    queue = deque(histories)
    state = defaultdict(lambda: [0, 0])
    answers = {u: [] for u in pair}
    while queue:
        u = queue.popleft()
        tape = histories[u]
        while position[u] < len(tape):
            op = tape[position[u]]
            assert op < 6
            if op < 3:
                v = roster[str(u)]["doors"][op]
                queues[u, v].append(tuple(state[u]))
                queue.append(v)
            else:
                v = roster[str(u)]["incoming"][op - 3]
                if not queues[v, u]:
                    break
                state[u] = list(map(max, state[u], queues[v, u].popleft()))
                if u in answers:
                    k = pair.index(u)
                    state[u][k] = len(answers[u]) + 1
                    answers[u].append(state[u][1 - k])
            position[u] += 1
    assert not any(queues.values())
    assert all(position[u] == len(tape) for u, tape in histories.items())
    if last is not None:
        last.update({u: m[0] for u, m in state.items()})
    return [answers[u] for u in pair]


def check():
    bounds()
    x, left, right = construction()
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    pair = json.loads(raw)
    data = pair["14"]
    assert data == pair["18"]
    roster = data["roster"]
    assert len(roster) == 454 and set(map(str, PATCH)) <= roster.keys()
    assert all(roster[str(v)] == ROSTER[str(v)] for v in PATCH)
    support(roster)
    arms = data["cases"]
    marks = data["marks"]
    assert arms["paid"][1:] == arms["blank"][1:]
    cal, _ = C["survey"]()

    def ledger(words):
        journal = C["P"]["ledger"](words, roster)
        issues = Counter({u: len(row) for u, row in journal.items()})
        credit = Counter(v for row in journal.values() for v in row)
        return issues, credit

    sent, heard = {}, {}
    for arm, n in (("paid", 20654), ("blank", 20648)):
        prep = C["PANEL"]["cases"][arm]["formation"]
        orders = arms[arm]
        assert ledger(orders[0])[0].total() == n
        before = {}
        for key in prep.keys() | orders[0].keys():
            before[key] = prep.get(key, "") + orders[0].get(key, "")
        sent[arm], heard[arm] = ledger(before)
        assert sent[arm].total() == n + (3 if arm == "paid" else 0)
        for i, job_count in [(1, 100), (2, 99)]:
            fresh = orders[i]
            joined = {
                u: before.get(u, "") + fresh.get(u, "")
                for u in before.keys() | fresh.keys()
            }
            assert witness(roster, joined) == [
                a + b for a, b in zip(marks[arm][0], marks[arm][i], strict=True)
            ]
            for name, tape in joined.items():
                h = int(name)
                tokens = [j for j in bytes.fromhex(tape) if j < 3]
                if tokens:
                    assert all(v == (tokens[0] + k) % 3 for k, v in enumerate(tokens))
                    if h in cal:
                        assert roster[name]["doors"][tokens[0]] == cal[h][0]
            origin = 2 if i == 1 else 25
            # A single released surplus determines a unique sequence.
            rows = C["P"]["ledger"](fresh, roster)
            ptr = Counter()
            now = origin
            while ptr[now] < len(rows[now]):
                prev = now
                now = rows[prev][ptr[prev]]
                ptr[prev] += 1
            assert ptr.total() == job_count == sum(map(len, rows.values()))
            assert str(now).endswith("576134")
    assert set(left) | set(right) <= set(map(int, roster))
    unequal = []
    for v in map(int, roster):
        out = sent["paid"][v] - sent["blank"][v]
        inc = heard["paid"][v] - heard["blank"][v]
        assert out == 9 * x[v] and inc % 3 == 0
        # Equal preparation before donor grants. Include the three at 2.
        assert 3 * int(v == 2) + left[v] - right[v] + inc - out == 0
        if inc:
            unequal.append(v)
    assert len(unequal) == 77
    assert [heard[k][2] for k in ("paid", "blank")] == [135, 129]
    assert [heard[k][0] for k in ("paid", "blank")] == [140, 149]
    for i in (1, 2):
        assert marks["paid"][i] == [[140, 142], [140, 141, 141]]
        assert marks["blank"][i] == [[140, 142], [149, 150, 150]]
    assert [m[-1] for m in marks["paid"][0]] == [139, 138]
    assert [m[-1] for m in marks["blank"][0]] == [139, 147]
    for j, offset, advances in ((0, 19, [22, 19]), (1, 30, [31, 32])):
        a, b = [marks[k] for k in ("paid", "blank")]

        def change(m, back):
            return m[1][j][0] - m[0][j][-1 - back]

        assert all(change(a, i) == change(b, i) for i in range(offset))
        assert [change(a, offset), change(b, offset)] == advances
    print(
        "402 and 405 exterior grants, all phases matched. Six-payment minimum. Fresh paths of 100 and 99 payments."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native settlements.")
    if sys.argv[1:]:
        assert sha256(repeat()).hexdigest() == DIGEST
    check()
