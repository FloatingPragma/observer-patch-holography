"""Repeat the q97 purchase. Fund a response on the named observer's receipt."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parents[5] / "experiments/tidal_shape/loops/listener_native.py"))
A = L["LAB"]
CASES = {"A": "3,3,0,0,0", "B": "4,1,1,0,0"}


def stage(base, arm, priority, reverse):
    row = L["SOURCE"][CASES[arm]]
    grants = {int(u): n for u, n in row["collar"]["grants"].items()}
    grants[46] -= 1
    grants[14] += 1
    assert base.credit[18] == 57
    for name, start in row["start"].items():
        u = int(name)
        assert start == [base.credit[u], base.debit[u], base.stock[u], base.hand[u]]
    parent = A["reserve"](base, grants)
    if priority:
        pr = base.a.priority.copy()
        pr[27] = pr[27, ::-1].copy()
        parent.a = replace(parent.a, priority=pr)
        parent.priority = pr
    A["advance_reserved"](parent, grants, limit=0)
    while parent.credit[186] < 15:
        assert not parent.settled
        parent.advance(limit=1, reverse=reverse)
    assert parent.credit[186] == 15 and parent.credit[233] == 5
    return parent


def take(base, parent, reverse, n, extras, arm):
    calls = {186: n} if n else {}
    bank = A["reserve"](parent, calls)
    A["advance_reserved"](bank, calls, limit=1, reverse=reverse)
    assert bank.credit[233] == 6
    for u in extras:
        assert bank.credit[u] == (6 if u == 233 else 23)
        assert bank.credit[u] - parent.credit[u] == 1
    if extras:
        bank = A["reserve"](bank, extras)
    A["advance_reserved"](bank, extras, reverse=reverse)
    assert bank.settled and not bank.remaining
    start = base.credit + base.debit
    names = np.flatnonzero(bank.credit + bank.debit != start)
    words = {str(u): bank.words(u)[start[u] :].tobytes().hex() for u in names}
    extra = {}
    for u in names:
        if str(u) not in L["SOURCE"][CASES[arm]]["roster"]:
            extra[str(u)] = [
                base.a.near[u].tolist(),
                bank.priority[u].tolist(),
                [int(v[u]) for v in (base.credit, base.debit, base.stock, base.hand)],
            ]
    return dict(
        words=words,
        extra=extra,
        loss=int(bank.stock[base.a.sink] - base.stock[base.a.sink]),
    )


def recipes():
    yield "plain", 0, {}
    yield "three", 2, {145: 2, 149: 2, 233: 1}
    yield "pair", 2, {145: 2, 233: 1}
    for n in range(1, 13):
        yield "home" + str(n), 0, {233: n}
    for n in (9, 10):
        yield "other" + str(n), n, {}
    yield "long", 0, {233: 40}
    yield "survey", 0, {233: 320}


def check(write):
    trials = {}
    repeats = set()
    for _, reverse, label, base in L["OLD"]["S"]["openings"]():
        if label not in CASES.values():
            continue
        arm = next(k for k in CASES if CASES[k] == label)
        for priority in (False, True):
            parent = stage(base, arm, priority, reverse)
            for name, n, extras in recipes():
                item = take(base, parent, reverse, n, extras, arm)
                key = f"{arm}/{int(priority)}/{name}"
                if not reverse:
                    assert key not in trials
                    trials[key] = item
                else:
                    assert item == trials[key]
                    repeats.add(key)
    assert repeats == trials.keys()
    assert len(trials) == 4 * len(list(recipes()))
    raw = json.dumps(trials, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if write:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(trials), "signed panels match both traversals.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    check(bool(sys.argv[1:]))
