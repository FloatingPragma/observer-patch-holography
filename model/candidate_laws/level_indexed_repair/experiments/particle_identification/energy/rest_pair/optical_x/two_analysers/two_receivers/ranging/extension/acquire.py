"""Commission one outer reflector at a time on the existing three-clock apparatus."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
CATCH, FORK = BASE["CATCH"], BASE["NATIVE"]["fork"]
X, A, L, R = (BASE[key] for key in ("X", "A", "L", "R"))
FAR = {L: 32676879, R: 32670725}
MOTORS = BASE["MOTORS"]
WINGS = {"direct": (), "left": (L,), "right": (R,), "both": (L, R)}
ALL = tuple(dict.fromkeys([X, L, R, *FAR.values(), *MOTORS.values()]))


def opening(b, ids):
    return {
        str(u): [int(x[ids[u]]) for x in (b.stock, b.hand, b.credit, b.debit)]
        for u in ALL
    }


def visiting(b, ids, names):
    before = b.credit + b.debit
    BASE["sweep"](b)
    pages = CATCH["delta"](b, before, names)
    issues = []
    for s, raw in pages.items():
        u = int(s)
        for w in bytes.fromhex(raw):
            if w % 8 < 3:
                issues.append((u, names[int(b.near[ids[u], w % 8])]))
    return pages, issues


def commission(caught, ids, names, wings):
    b = FORK(caught)
    jobs = []
    commands = [(u, FAR[u] if u in wings else X) for u in (L, R)]
    commands += [(FAR[u], u) for u in wings]
    for u, target in commands:
        i = ids[u]
        assert b.stock[i] in (0, 1) and b.debit[i] == 0
        turns = (list(b.near[i]).index(ids[target]) - int(b.hand[i])) % 3
        grants = turns + 1 - int(b.stock[i])
        BASE["ORIGINAL"]["grant"](b, [i] * grants)
        receipts = []
        while int(b.debit[i]) < turns:
            pages, edges = visiting(b, ids, names)
            if pages:
                assert len(edges) == turns and all(payer == u for payer, _ in edges)
                receipts.append(pages)
                for _, v in edges:
                    BASE["retire"](b, ids[v])
        CATCH["service"](b, ids, [])
        assert b.stock[i] == 1 and b.near[i, b.hand[i]] == ids[target]
        jobs.append([u, target, grants, receipts])
    return b, jobs


def trial(start, ids, names, wings, order, control):
    b = FORK(start)
    if order != "native":
        roster = b.priority.copy()
        other = [v for v in roster[ids[X]] if v != ids[A]]
        roster[ids[X]] = [ids[A], *other] if order == "first" else [*other, ids[A]]
        b.priority, b.a = roster, replace(b.a, priority=roster)
    if control == "vacant":
        assert len(wings) == 1 and b.stock[ids[FAR[wings[0]]]] == 1
        BASE["retire"](b, ids[FAR[wings[0]]])
    motors = set(MOTORS.values())
    funding = {str(u): 3 * BASE["TURNS"] + 1 - int(b.stock[ids[u]]) for u in motors}
    for u, n in funding.items():
        BASE["ORIGINAL"]["grant"](b, [ids[int(u)]] * n)
    issued, ticks, returns = False, 0, set()
    steps = []
    for _ in range(45):
        pages, edges = visiting(b, ids, names)
        withdrawn = []
        for u, v in edges:
            if u in motors or (u, v) == (X, A) or (u in (L, R) and v == X):
                BASE["retire"](b, ids[v])
                withdrawn.append([u, v])
            if u in (L, R) and v == X:
                returns.add(u)
            ticks += (u, v) == (A, X)
        launch = not issued and control != "dark" and ticks == 1
        if launch:
            BASE["ORIGINAL"]["grant"](b, [ids[X]] * 3)
            issued = True
        if pages:
            steps.append([pages, sorted(withdrawn), launch])
        if returns == {L, R} or (control in ("vacant", "dark") and ticks == 8):
            break
    else:
        raise AssertionError("No enrolled closing event")
    assert (
        int(b.stock.sum())
        == int(start.stock.sum()) + sum(funding.values()) + 3 * issued
    )
    return dict(funding=funding, steps=steps, final=opening(b, ids))


def campaign(width, sense):
    c, ids, names = CATCH["caught"](width, sense, 1, 0, 0)
    work = CATCH["meter"](FORK(c), ids, names, (1, 1))
    assert work == CATCH["reference_books"]()[f"{sense}/1"]["rows"]["0/0"]["work"]
    setups, seen = {}, set()
    for label, wings in WINGS.items():
        ready, jobs = commission(c, ids, names, wings)
        runs = {
            priority: trial(ready, ids, names, wings, priority, "live")
            for priority in ("native", "first", "last")
        }
        if len(wings) == 1:
            runs["vacant"] = trial(ready, ids, names, wings, "native", "vacant")
        if len(wings) == 2:
            runs["dark"] = trial(ready, ids, names, wings, "native", "dark")
        for _, _, _, pages in jobs:
            for row in pages:
                seen.update(row)
        for r in runs.values():
            for row, _, _ in r["steps"]:
                seen.update(row)
        setups[label] = dict(jobs=jobs, ready=opening(ready, ids), runs=runs)
    chart = {
        k: [[names.get(int(i)) for i in a[ids[int(k)]]] for a in (c.near, c.priority)]
        for k in sorted(seen | set(map(str, ALL)))
    }
    return dict(caught=opening(c, ids), work=work, chart=chart, setups=setups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = {}
    for sense in (-1, 1):
        small, wide = campaign(3, sense), campaign(4, sense)
        assert all(small[k] == wide[k] for k in ("caught", "work", "setups"))
        data[str(sense)] = wide
        print(f"Both physical collars match on {sense}.", flush=True)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
