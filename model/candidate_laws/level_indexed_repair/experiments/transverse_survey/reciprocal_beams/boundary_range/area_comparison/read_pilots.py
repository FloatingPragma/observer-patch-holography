"""Use the paired funding and transfer records to identify the true distal returns."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_load import ARMS, CALLER, after_source, book, incidence, load, source_prefix  # noqa: E402


def traces(state, trial, enrolled=None):
    words = book(trial["words"])
    rows, _, _, sent, got, _, _ = incidence(state, words)
    assert sent.keys() == got.keys()
    if enrolled is None:
        enrolled = {h for pair in ARMS for h in pair}
    marks = set(map(tuple, trial["marks"]))
    assert len(marks) == len(trial["marks"]) and all(h in enrolled for h, _ in marks)
    # Each of these four homes starts with one resident unit. Identify the
    # exclusive surplus at every actual issue, including separately funded pilots.
    parent = {}
    seen_marks = set()
    for home in enrolled:
        inventory = []
        for h, entry, _, op, t, _ in rows:
            if h != home:
                continue
            mark = (h, entry - 1)
            if mark in marks:
                seen_marks.add(mark)
                inventory.append(None)
            if op >= 3:
                inventory.append(t)
            else:
                assert len(inventory) == 1
                parent[t] = inventory.pop()
        assert not inventory
    assert seen_marks == marks
    paths = []
    for last, at in sorted(got.items(), key=lambda pair: rows[pair[1]][1]):
        if rows[at][0] != CALLER:
            continue
        tickets = [last]
        pilot = False
        while tickets[0][0] != CALLER:
            prior = parent[tickets[0]]
            if prior is None:
                pilot = True
                break
            assert rows[got[prior]][0] == tickets[0][0]
            assert rows[got[prior]][1] < rows[sent[tickets[0]]][1]
            tickets.insert(0, prior)
        homes = [t[0] for t in tickets] + [CALLER]
        far = next((h for h in (13, 51) if h in homes), None)
        paths.append(
            dict(
                kind="pilot" if pilot else ("far" if far else "near"),
                homes=homes,
                issued=rows[sent[tickets[0]]][:3],
                received=rows[at][:3],
                tickets=tickets,
            )
        )
    return words[CALLER], paths, Counter(h for h, _ in marks)


def constraints(tracks):
    science = [r for r in tracks if r["kind"] == "far"]
    out = {}
    for i, first in enumerate(science):
        n13 = n51 = 0
        for j in range(i, len(science)):
            row = science[j]
            assert j == i or science[j - 1]["received"][1] < row["issued"][1]
            if 13 in row["homes"]:
                n13 += 1
            else:
                assert 51 in row["homes"]
                n51 += 1
            limit = row["received"][2] + 1 - first["issued"][2]
            counts = (n13, n51)
            out[counts] = min(out.get(counts, limit), limit)
    return out


def maximum_product(bounds):
    """Exact product supremum on the polygon defined by the pulse inequalities."""
    lines = [(-1, 0, 0), (0, -1, 0), *((a, b, c) for (a, b), c in bounds.items())]
    candidates = set()
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        det = a * e - b * d
        if det:
            candidates.add((Q(c * e - b * f, det), Q(a * f - c * d, det)))
    for a, b, c in lines:
        if a > 0 and b > 0:
            candidates.add((Q(c, 2 * a), Q(c, 2 * b)))
    return max(
        (x * y, x, y)
        for x, y in candidates
        if all(a * x + b * y <= c for a, b, c in lines)
    )


def verify():
    raw = load(HERE / "pilot-books.json.gz")
    assert set(raw) == {f"{s}/{m}" for s in (1501, 1502) for m in range(16)}
    budgets = {}
    witnesses = {}
    assessments = {}
    for seed in (1501, 1502):
        prefix, cold = source_prefix(seed)
        for m in range(16):
            st = after_source(cold, book(prefix[str(m)]["words"]))
            both = raw[f"{seed}/{m}"]
            early, e_routes, e_marks = traces(st, both["early"])
            late, l_routes, l_marks = traces(st, both["late"])
            assert early == late and e_marks == l_marks
            assert all(
                x["received"] == y["received"] and x["tickets"][-1] == y["tickets"][-1]
                for x, y in zip(e_routes, l_routes, strict=True)
            )
            assert all(x["kind"] != "far" for x in l_routes)
            assert all(x["kind"] != "pilot" for x in e_routes)
            changes = [
                (x, y)
                for x, y in zip(e_routes, l_routes, strict=True)
                if x["kind"] == "far"
            ]
            assert all(y["kind"] == "pilot" for _, y in changes)
            paired = Counter(x["homes"][1] for x, y in changes)
            assert all(paired[h] > 0 for h in (26, 30))
            if m == 0:
                witnesses[str(seed)] = {
                    str(h): next(
                        {"early": x, "late": y}
                        for x, y in changes
                        if x["homes"][1] == h
                    )
                    for h in (26, 30)
                }
            limits = constraints(e_routes)
            area8, x, y = maximum_product(limits)
            key = str((str(area8 / 8), str(x), str(y)))
            assessments.setdefault(key, []).append([seed, m])
            budgets[f"{seed}/{m}"] = dict(
                pilots=dict(e_marks),
                actualFarReturns=dict(paired),
                totalReturns=len(e_routes),
                bounds={f"{i},{j}": k for (i, j), k in sorted(limits.items())},
                areaPerSquaredLightCredit=str(area8 / 8),
                at=[str(x), str(y)],
            )
    return dict(witnesses=witnesses, bySource=budgets, areaCaps=assessments)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    data = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    target = HERE / "pilot-readings.json"
    if args.record:
        target.write_text(data)
    assert target.read_text() == data
    print(
        "Both funding orders, true distal returns and one-clock area bounds verified."
    )
