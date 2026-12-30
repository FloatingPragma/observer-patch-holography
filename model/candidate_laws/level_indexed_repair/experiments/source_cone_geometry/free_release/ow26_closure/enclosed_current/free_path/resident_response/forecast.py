"""Freeze named free-flight forks using only old signed preparation books."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "retained_grant/readout.py"))
FLIGHT = run_path(str(HERE.parent / "read.py"))


def route(start, books, offices, sink):
    return FLIGHT["recorded_route"](start, books, offices, sink)[0]


def suffix_cut(walk):
    """Latest nontrivial suffix whose emitting observers start on the same door."""
    remaining = Counter(walk[:-1])
    used = set()
    bad = set()
    for j in range(len(walk) - 2, 0, -1):
        u = walk[j]
        used.add(u)
        remaining[u] -= 1
        if remaining[u] % 3:
            bad.add(u)
        else:
            bad.discard(u)
        if not bad and u != walk[0]:
            return j
    return None


def forecast(panel, budget):
    sink, source = panel["sink"], panel["src"][0]
    buyer = panel["buyers"][0]
    roster = {int(u): x[:2] for u, x in panel["roster"].items()}
    contacts = {u: x[0] for u, x in roster.items()}
    blank, supplement, _ = panel[f"{buyer}/{budget}"]
    walk = route(source, supplement[3], roster, sink)
    if walk[-1] != sink:
        return {"excluded": "supplement filled a vacancy"}
    j = suffix_cut(walk)
    if j is None:
        return {"excluded": "no matched collector suffix"}
    t = walk[j]
    from_s, from_t = (FLIGHT["ranges"](x, contacts, sink) for x in (source, t))
    prefix, suffix = Counter(walk[:j]), Counter(walk[j:-1])
    # Native next issue comes from the last signed debit, not an opening rotor.
    ready = {}
    for home, tape in blank[3].items():
        issues = [d for d in bytes.fromhex(tape) if d < 3]
        if issues:
            ready[int(home)] = (issues[-1] + 1) % 3
    candidates = {True: [], False: []}
    for u in sorted(ready):
        if prefix[u] % 3 or from_s[u] < 3 or from_t[u] < 2:
            continue
        first = (ready[u] + suffix[u]) % 3
        v = contacts[u][first]
        if v not in ready or from_s[v] < 3 or from_t[v] < 2:
            continue
        ctl = (ready[v] + suffix[v]) % 3
        exp = (ctl + prefix[v]) % 3
        if {sink, source, t}.intersection((contacts[v][exp], contacts[v][ctl])):
            continue
        candidates[ctl != exp].append((from_s[v], v, u, first, ctl, exp))
    rows = []
    changed = sorted(candidates[True])
    quiet = sorted(candidates[False])
    if changed:
        for index in sorted({0, len(changed) // 2, len(changed) - 1}):
            item = changed[index]
            rows.append(item)
            control = next((c for c in quiet if c[0] == item[0]), None)
            if control and control not in rows:
                rows.append(control)
    return dict(payer=buyer, budget=budget, matched_payer=t, cut=j,
                prefix_and_suffix=[j, len(walk)-1-j],
                eligible_fork_and_quiet=[len(changed), len(quiet)], launches=rows)


def make():
    books = OLD["archive"]("calibration")
    return {f"{key}/{n}": forecast(panel, n)
            for key, panel in books.items() for n in (32, 128)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    guesses = make()
    data = json.dumps(guesses, indent=2) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:] == ["--freeze"]:
        with path.open("x") as handle:
            handle.write(data)
    assert path.read_text() == data
    for key, case in guesses.items():
        print(key, case.get("prefix_and_suffix"), case.get("eligible_fork_and_quiet"), len(case.get("launches", [])))
