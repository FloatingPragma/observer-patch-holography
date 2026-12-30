"""Carry a dated source record on the two actual R-to-X science payments."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "acquire.py"))
SECOND = run_path(str(HERE.parents[1] / "secondary/acquire.py"))
G, LAB = B["G"], B["LAB"]
X, R, L, D = (B[k] for k in ("X", "R", "L", "D"))
P, J = B["SIDE_FIRST"], B["SIDE_SECOND"]
U = LAB["peers"](L)[0]
Z, V = 32670748, 32670751
READERS = (P, J, R, X, L, U, Z)


def prepared(width, sense):
    ids, cases = G["prepare"](width, sense, R)
    orig = cases["optical"]
    cuts = {}
    for marked in (True, False):
        masks = orig.a.mask.copy()
        for u, bit in ((R, 1), (P, 2 * marked), (L, 4)):
            assert orig.credit[ids[u]] == orig.debit[ids[u]] == 0
            masks[ids[u]] = bit
        cold = SECOND["blank"](
            replace(orig.a, stock=orig.opening_stock.copy(), mask=masks)
        )
        caught, prior = SECOND["BASE"]["travel"](cold, ids, [1940])
        assert prior == LAB["book"](orig)
        assert SECOND["BASE"]["capacity"](caught) == SECOND["BASE"]["capacity"](orig)
        assert not caught.page.any()
        cuts[marked] = caught
    return ids, cuts


def exposure(orig, ids, first, second, gate, replace_work):
    # One spare reservation keeps the ordinary active-collection account.
    funding = {
        ids[P]: 10,
        ids[J]: 24,
        ids[R]: 4,
        ids[L]: 3,
        ids[X]: 3,
        ids[U]: 10,
        ids[V]: 10,
    }
    b = LAB["reserve"](orig, funding)
    events = []
    custody = []
    pages = {}

    def page(u):
        v = int(b.page[ids[u], 0])
        if not v:
            return None
        home, lane = b.a.address((v & 0xFFFFFFFF) - 1)
        return [2 * int(home) + lane, v >> 32]

    def seal(name):
        pages[name] = [page(u) for u in READERS]

    def grant(u, n=1):
        LAB["admit"](b, [ids[u]] * n, limit=0)

    def pay(u):
        assert LAB["ATTEMPT"](b, ids[u])
        w = int(b.words(ids[u])[-1])
        v = LAB["peers"](u)[w % 8]
        got = int(b.words(ids[v])[-1])
        assert got // 8 == w // 8
        events.append([u, v, w, got, int(b.debit[ids[u]]), int(b.credit[ids[v]])])
        return v

    def park(u):
        i = ids[u]
        assert b.stock[i] >= 2
        custody.append([len(events), u, int(b.stock[i]), int(b.stock[b.a.sink])])
        b.stock[i] -= 1
        b.stock[b.a.sink] += 1

    for frame in (first, second):
        for slot in range(1, 5):
            source = P if slot == frame else J
            while True:
                grant(source)
                if pay(source) == R:
                    break
            park(R)
    seal("source")
    after_setup = len(events)

    def guard():
        grant(L, 3)
        for _ in range(3):
            dest = pay(L)
        assert dest == X
        park(X)

    if gate == "early":
        guard()
    grant(R, 4)
    prefix = []
    for k in range(4):
        v = pay(R)
        prefix.append(len(events) - 1)
        if v == X:
            if replace_work:
                park(X)
            if k == 0:
                seal("first")
                if gate == "late":
                    guard()
    if replace_work:
        grant(X, 2)
    seal("inputs")
    for u in (X, X, L):
        v = pay(u)
        prefix.append(len(events) - 1)
        if u == X and v == R:
            seal("return")
        if u == X and v == L:
            seal("side")
    seal("witness")
    report_start = len(events)
    stamp = page(U)
    recognized = stamp is not None and stamp[0] == R
    sector = (stamp[1] - 1) % 4 if recognized else None
    answers = (recognized, sector in (0, 1), sector in (0, 3))
    # The source does not schedule the report. A fixed middle opportunity
    # belongs to V. Only U's locally retained page selects early versus late.
    grant(U, 10)
    grant(V, 10)
    for early in answers:
        for sender in (U, V) if early else (V, U):
            for _ in range(3):
                pay(sender)
    seal("report")
    z = int(ids[Z])
    return dict(
        events=events,
        custody=custody,
        setup=after_setup,
        report_start=report_start,
        local_report=[b.words(z).tobytes().hex(), page(Z)],
        science=prefix,
        pages=pages,
    )


def collect(width, sense):
    ids, cuts = prepared(width, sense)
    rows = {}
    settings = [
        (f, s, g, False, True)
        for f in range(5)
        for s in range(1, 5)
        for g in ("early", "late")
    ]
    settings.extend((f, 4, "early", True, True) for f in (0, 1, 4))
    settings.extend((f, 4, "early", False, False) for f in (0, 1))
    for f, s, g, repl, marked in settings:
        key = f"{f}/{s}/{g}/{int(repl)}/{int(marked)}"
        rows[key] = exposure(cuts[marked], ids, f, s, g, repl)
    touched = {u for row in rows.values() for a, v, *_ in row["events"] for u in (a, v)}
    b = cuts[True]
    chart = {
        u: [
            list(LAB["peers"](u)),
            [
                2 * b.a.names[int(i) // 2] + int(i) % 2
                for i in b.priority[ids[u]]
                if i >= 0
            ],
        ]
        for u in touched
    }
    past = {u: b.words(ids[u]).tobytes().hex() for u in touched}
    return dict(rows=rows, chart=chart, past=past, readers=READERS)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {str(w): {str(s): collect(w, s) for s in (1, -1)} for w in (3, 4)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Both optical senses and physical collars reproduced.")
