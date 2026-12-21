"""Read the meeting's causal past and compare all face descents without that meeting."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import balance, journal, launch

OUT = Path(__file__).with_suffix(".json")
GRAPH = balance.read.GRAPH
C = GRAPH.cycles
CONTACTS = {(2, 3), (9, 19), (7, 16), (10, 11), (5, 15), (8, 17)}


def active(x):
    return np.flatnonzero(abs(C.T @ x) >= 3).tolist()


@cache
def credits(edges):
    """All totals before face stability if no further load transfer is allowed."""
    x = np.array(edges)
    totals = set()
    for j in active(x):
        v = C[:, j]
        s = int(v @ x)
        work = 2 * abs(s) - 5
        y = x - np.sign(s) * v
        assert int(x @ x - y @ y) == work > 0
        totals.update(work + n for n in credits(tuple(y)))
    return frozenset(totals or {0})


def cut(events):
    # Walking the local lists backwards. Even a failed shared question
    # brings every participant's previous questions into this past.
    (pivot,) = [i for i, row in enumerate(events) if row[3:] == [0]]
    need = set(balance.members(*events[pivot][:2]))
    ancestors = set()
    for i in reversed(range(pivot)):
        homes = balance.members(*events[i][:2])
        if need.intersection(homes):
            ancestors.add(i)
            need.update(homes)
    return pivot, ancestors


def replay(events, case, endpoint):
    t = case[0]
    pivot, past = cut(events)
    edge = events[pivot][1]
    homes = balance.members(0, edge)
    holders = {0: t, 13: -t}
    x = np.zeros(len(balance.EDGES), int)

    def apply(rows):
        bills = 0
        paid = []
        for kind, j, mask, *info in rows:
            if not info:
                continue
            if kind == 1:
                v = C[:, j]
                s = int(v @ x)
                assert mask == 31 and info[1] == 2 * abs(s) - 5 > 0
                x[:] -= np.sign(s) * v
                paid.append(info[1])
            else:
                sign, slot, w = info
                pair = balance.members(kind, j)
                f = (2 * slot - 1) * sign
                assert kind == 0 and mask == 3 and 1 + 2 * x[j] * f == w
                assert holders.pop(pair[slot]) == sign and pair[1 - slot] not in holders
                holders[pair[1 - slot]] = sign
                x[j] += f
                bills += w
        return bills, paid

    bills, earlier = apply(events[i] for i in sorted(past))
    assert set(holders) == set(homes) and holders[homes[0]] == -holders[homes[1]]
    before = int(x @ x)
    assert before == bills - sum(earlier)
    old = active(x)
    rivals = sorted(credits(tuple(x)))
    # Reconstruct the strict step from the two held signs.
    blank = x[edge] == 0
    x[edge] -= holders[homes[0]]
    after = int(x @ x)
    new = active(x)
    step = after - before
    assert credits(tuple(x)) == {after - balance.FLOOR}
    if not old:
        assert (blank and homes in CONTACTS) == bool(new)
        assert len(new) == (2 if after > balance.FLOOR else 0)
    # Any incomparable events can be evaluated after this cut.
    cost, later = apply(
        row for i, row in enumerate(events) if i not in past and i != pivot
    )
    assert cost == 0 and x.tolist() == endpoint and not active(x)
    assert int(x @ x) == balance.FLOOR == after - sum(later)
    site, m, bill, totals, receipts = balance.classify(events, t)
    assert holders[site] == -t and totals == dict(
        past=sum(earlier), unordered=0, future=sum(later)
    )
    index = balance.read.follow(t, case[2])["I"]
    assert after == m + 1 + bill + 2 * t * index - sum(earlier)
    if not old and later:
        assert later == [1] and receipts[-1][3] in new
    return dict(
        edge=list(homes),
        before=before,
        step=step,
        after=after,
        old=old,
        new=new,
        past=sum(earlier),
        later=later,
        rivals=rivals,
        trigger=receipts[-1][1:] if not old and later else None,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    files = (
        gzip.decompress(journal.ARCHIVE.read_bytes()),
        gzip.decompress(launch.ARCHIVE.read_bytes()),
        journal.EDGES.read_bytes(),
    )
    pins = json.loads(balance.OUT.read_text())
    for key, data in zip(("sha256", "launch", "edges"), files, strict=True):
        assert sha256(data).hexdigest() == pins[key]
    archive, cases, edges = map(json.loads, files)
    rows = [
        replay(events, case, endpoint)
        for events, case, endpoint in zip(archive, cases, edges, strict=True)
    ]
    stable = [r for r in rows if not r["old"]]
    triggers = [i for i, r in enumerate(rows) if r["trigger"]]
    assert all(cases[i][0] == 1 for i in triggers)
    types = Counter((r["before"], r["step"], len(r["later"])) for r in stable)
    deltas = Counter(
        (sum(r["later"]) - max(r["rivals"]), sum(r["later"]) - min(r["rivals"]))
        for r in rows
    )
    exposure = []
    for n in sorted(set(len(r["old"]) for r in rows)):
        entries = [r for r in rows if len(r["old"]) == n]
        exposure.append(
            [
                n,
                len(entries),
                sum(bool(r["later"]) for r in entries),
                sum(sum(r["later"]) for r in entries),
                sum(bool(set(r["new"]) - set(r["old"])) for r in entries),
            ]
        )
    future = sum(sum(r["later"]) for r in rows)
    stable_paid = sum(sum(r["later"]) for r in stable)
    return dict(
        reported=len(rows),
        stable=len(stable),
        prior_active=len(rows) - len(stable),
        stable_types=[[*key, n] for key, n in sorted(types.items())],
        triggers=triggers,
        receipts=[rows[i]["trigger"] for i in triggers],
        past=sum(r["past"] for r in rows),
        future=future,
        stable_paid=stable_paid,
        active_paid=future - stable_paid,
        exposure=exposure,
        without_strict=[sum(f(r["rivals"]) for r in rows) for f in (min, max)],
        ambiguous=sum(len(r["rivals"]) > 1 for r in rows),
        differences=[[*key, n] for key, n in sorted(deltas.items())],
        suppressed=[i for i, r in enumerate(rows) if r["old"] and not r["later"]],
        examples={str(i): rows[i] for i in (9, 21, 34, 101)},
    )


def verify():
    result = collect()
    if result != json.loads(OUT.read_text()):
        raise ValueError("Meeting classification changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
