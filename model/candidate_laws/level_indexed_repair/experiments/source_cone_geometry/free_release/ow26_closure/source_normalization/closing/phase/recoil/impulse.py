"""Which last reports can identify both sender and order on the four releases?"""

from collections import defaultdict, deque
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from types import FunctionType
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "check.py"))
V = B["V"]
L, R = B["outputs"]()
M = B["R"][str(V)]["doors"][2]
ARMS = B["ARMS"]
CHOICES = [(d, o) for d in B["DONORS"] for o in B["ORDERS"]]
GAPS = {
    V: {12: 1, 48: -1, 102: -3, 120: -1},
    L: {15: 1, 25: 1, 97: -3, 99: -2, 101: -1},
}
CALLS = {
    V: [12, 48, 102, 120],
    L: [V, 15, 25, 97, 99, 101],
    M: [V, 25, 101],
    R: [M, 120],
}


def books():
    raw = gzip.decompress((B["HERE"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == B["DIGEST"]
    return json.loads(raw)


def acquire():
    import numpy as np

    data = books()
    results = {}
    solo = B["singles"]()

    def visit(arm, done, mesh, loc, reverse):
        from continuation import advance_reserved, reserve

        start = done.debit + done.credit

        def pages(trial):
            after = trial.debit + trial.credit
            assert (
                trial.settled
                and not trial.stock[mesh.sink]
                and start[mesh.sink] == after[mesh.sink]
            )
            out = {}
            for q in np.flatnonzero(after != start):
                j = int(q)
                h = str(2 * mesh.names[j // 2] + j % 2)
                out[h] = trial.words(j)[int(start[j]) : int(after[j])].tobytes().hex()
            return out

        rows = []
        v = loc(V)
        for donor, order in CHOICES:
            x = loc(donor)
            trial = reserve(done, [x, v])
            if order == "serial":
                advance_reserved(trial, [x], reverse=reverse)
                assert pages(trial) == solo[str(donor)]
                advance_reserved(trial, [v], reverse=reverse)
            else:
                advance_reserved(trial, [x, v], reverse=reverse)
            assert (
                not trial.remaining and pages(trial) == data[str(donor)][order]["pages"]
            )
            rows.append(
                trial.front[observer % 2, : int(trial.credit[loc(observer)])].tolist()
            )
        assert (
            results.setdefault(arm, {})
            .setdefault(str(observer), {})
            .setdefault(str(peer), rows)
            == rows
        )

    old = B["N"]["acquire"]
    for observer, peers in CALLS.items():
        for peer in peers:
            even, odd = sorted((observer, peer), key=lambda h: h % 2)
            assert even % 2 == 0 and odd % 2 == 1
            register = FunctionType(old.__code__, old.__globals__ | {"U": even})
            register(odd, visit)
    return results


DIGEST = "50ab9d75e0f381a7eaa499eda4b544ce1678d889e736bd45969238db3f97823d"


def reports(tapes, roster, initial):
    # Stamps are independent of the other monitor. Store all positive marks
    # together, replacing a station's dictionary only on a receipt.
    inbox = defaultdict(deque)
    pending = deque(tapes)
    last = initial.copy()
    logs = defaultdict(list)
    while pending:
        u = pending.popleft()
        row = tapes[u]
        while row:
            word = row[0]
            assert word < 6
            if word < 3:
                v = roster[str(u)]["doors"][word]
                inbox[u, v].append(last.get(u, {}))
                pending.append(v)
            else:
                v = roster[str(u)]["incoming"][word - 3]
                if not inbox[v, u]:
                    break
                now = last.get(u, {}).copy()
                for p, mark in inbox[v, u].popleft().items():
                    if mark > now.get(p, 0):
                        now[p] = mark
                now[u] = now.get(u, 0) + 1
                last[u] = now
                logs[u].append(now)
            row.popleft()
    assert not any(tapes.values()) and not any(inbox.values())
    return logs, last


def compatible(observer, values):
    return {p: v for p, v in values.items() if p % 2 != observer % 2}


def subtract(a, b):
    return {
        p: a.get(p, 0) - b.get(p, 0)
        for p in a.keys() | b.keys()
        if a.get(p, 0) != b.get(p, 0)
    }


def check():
    raw = (HERE / "impulse.json").read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    native = json.loads(raw)
    if sys.argv[1:]:
        assert acquire() == native
    data = books()
    roster = B["R"] | data["extra"]
    for arm in ARMS:
        old = {u: deque(t) for u, t in B["M"]["previous"](arm).items()}
        initial, past = reports(old, roster, {})
        assert len(past) == 453
        fresh = []
        readings = []
        for index, (d, order) in enumerate(CHOICES):
            pages = data[str(d)][order]["pages"]
            signed, _ = B["routes"](pages, roster, d, order == "serial")
            tapes = {int(h): deque(bytes.fromhex(t)) for h, t in pages.items()}
            logs, _ = reports(tapes, roster, past)
            # Retain all compatible new stamps and the positions of grants.
            fresh.append(
                {
                    u: (t, [compatible(u, mark) for mark in logs[u]])
                    for u, t in signed.items()
                }
            )
            readings.append({u: compatible(u, logs[u][0]) for u in CALLS})
            for u, peers in CALLS.items():
                assert len(logs[u]) == 1
                for p in peers:
                    expected = [marks.get(p, 0) for marks in initial[u] + logs[u]]
                    assert native[arm][str(u)][str(p)][index] == expected
        for a, b in (fresh[:2], fresh[2:]):
            assert {u for u in a.keys() | b.keys() if a.get(u) != b.get(u)} == {V, L}
        for u in (V, L):
            for j in (0, 1):
                a, b = readings[j][u], readings[j + 2][u]
                assert subtract(a, b) == ({} if u == L and not j else GAPS[u])
                # Every differing mark exceeds the old maximum in both cells.
                for p in GAPS[u]:
                    assert min(a[p], b[p]) > past.get(u, {}).get(p, 0)
        assert fresh[0][V][0] == fresh[2][V][0] == (6, 1, 4, 2)
        assert fresh[1][V][0] == fresh[3][V][0] == (4, 1, 6, 2)
        assert all(case[L][0] == (4,) for case in fresh)
        baseline = past[M][25] + past[M][101]
        assert baseline == (207 if arm == "paid" else 189)
        for (d, order), y in zip(CHOICES, readings, strict=True):
            serial = order == "serial"
            assert y[L][V] == 2 + serial and y[M][V] == 3 and y[R][M] == 3
            assert y[R][120] == 45 + (d == 48)
            assert y[V][12] + y[V][48] == (181 if arm == "paid" else 169)
            assert y[L][25] + y[L][101] == baseline + 12 * serial
            assert y[M][25] + y[M][101] == baseline + 12
    assert [sum(map(abs, x.values())) for x in GAPS.values()] == [6, 8]
    print(
        "Schedule affects only V and L. Four and five distinguishing reports. M predicts L with shift 0 or 12."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native registration.")
    check()
