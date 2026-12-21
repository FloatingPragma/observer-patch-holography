"""Recover the contact graph from paid groups. Predict payments from stable meetings."""

from collections import Counter, deque
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

from . import balance, journal, launch, trigger_records

OUT = Path(__file__).with_suffix(".json")


def capture(cases, stable):
    """Replay just the survey and eligible tests, keeping names from ready answers."""
    groups = set()
    meetings = []
    count = 0
    for n, case in enumerate(cases):
        survey = len(groups) < 12
        if not survey and not stable[n]:
            continue
        meeting = []
        clocks = Counter()

        def observe(_op, _actors, record, answers):
            nonlocal count
            ready = [
                int(z["home"])
                for z in answers
                if z["kind"] == "readiness" and z["answer"] == "ready"
            ]
            if survey:
                if record["outcome"] == "released" and len(groups) < 12:
                    count += 1
                    groups.add(tuple(sorted(ready)))
                return
            clocks.update(ready)
            outcome = record["outcome"]
            if outcome != "strict" and not (meeting and outcome == "released"):
                return
            delta = [
                b - a
                for a, b in zip(
                    record["before"]["reserve2"],
                    record["after"]["reserve2"],
                    strict=True,
                )
            ]
            assert sum(delta) % 2 == 0
            if outcome == "strict":
                assert not meeting and len(ready) == 2
                meeting.extend([n, *sorted(ready), sum(delta) // 2])
            else:
                (payee,) = [h for h, d in zip(ready, delta, strict=True) if d]
                meeting.append([sorted(ready), payee, clocks[payee], sum(delta) // 2])

        assert launch.one(n, observe) == case
        if survey:
            cutoff = n
        else:
            meetings.append(meeting)
    return dict(
        cutoff=cutoff,
        payments=count,
        groups=list(map(list, sorted(groups))),
        meetings=meetings,
    )


def recover(groups):
    assert len(groups) == len(set(map(tuple, groups))) == 12
    assert all(len(g) == 5 and g == sorted(set(g)) for g in groups)
    counts = Counter(p for g in groups for p in combinations(g, 2))
    assert Counter(counts.values()) == {1: 60, 2: 30}
    edges = sorted(p for p, k in counts.items() if k == 2)
    adj = {h: set() for g in groups for h in g}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    assert len(adj) == 20 and all(len(d) == 3 for d in adj.values())
    return edges, adj


def distance(adj, origin):
    d = {origin: 0}
    queue = deque([origin])
    while queue:
        h = queue.popleft()
        for v in adj[h]:
            if v not in d:
                d[v] = d[h] + 1
                queue.append(v)
    assert len(d) == len(adj)
    return d


def predict(groups, d, u, v, refund):
    if refund != 1 or d[u] != d[v]:
        return [], []
    faces = [g for g in groups if u in g and v in g]
    payees = sorted(set().union(*faces))
    assert len(faces) == 2 and len(payees) == 8
    return faces, payees


def collect(raw=None):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    events, cases = (
        json.loads(gzip.decompress(a.read_bytes()))
        for a in (journal.ARCHIVE, launch.ARCHIVE)
    )
    ends = json.loads(journal.EDGES.read_bytes())
    rows = [
        trigger_records.replay(*args) for args in zip(events, cases, ends, strict=True)
    ]
    if raw is None:
        raw = capture(cases, [not r["old"] for r in rows])
    groups, cutoff, held = raw["groups"], raw["cutoff"], raw["meetings"]
    edges, adj = recover(groups)
    radii = {h: distance(adj, h) for h in sorted(adj)}
    d = radii[0]
    assert [h for h, steps in d.items() if steps == max(d.values())] == [13]
    assert all(d[h] + radii[13][h] == d[13] for h in d)
    assert [m[0] for m in held] == [
        i for i, r in enumerate(rows) if i > cutoff and not r["old"]
    ]
    wrong = dict.fromkeys(radii, 0)
    by_refund = by_radius = 0
    triggers = []
    support = {}
    for n, u, v, refund, *observed in held:
        assert (u, v) in edges and refund in (1, 3)
        faces, payees = predict(groups, d, u, v, refund)
        r = rows[n]
        last = cases[n][2][-1]
        assert [u, v] == r["edge"] and refund == last[-1] - last[-2] == 2 - r["step"]
        assert r["later"] == ([1] if faces else []) and len(observed) == bool(faces)
        assert faces == sorted(sorted(balance.members(1, k)) for k in r["new"])
        if faces:
            triggers.append(n)
            support[f"{u}-{v}"] = dict(groups=faces, payees=payees)
            h, tick, k, credit = r["trigger"]
            assert observed == [[sorted(balance.members(1, k)), h, tick, credit]]
            assert observed[0][0] in faces and h in payees
        by_refund += (refund == 1) != bool(observed)
        by_radius += (d[u] == d[v]) != bool(observed)
        for origin, radius in radii.items():
            wrong[origin] += (refund == 1 and radius[u] == radius[v]) != bool(observed)
    # Independent audit after inference. No contact or face numbers enter recover().
    assert list(map(list, edges)) == sorted(balance.EDGES)
    seen = set()
    payments = 0
    for i, flight in enumerate(events):
        for kind, k, mask, *info in flight:
            if kind == 1 and info:
                payments += 1
                seen.add(tuple(sorted(balance.members(1, k))))
                if len(seen) == 12:
                    break
        if len(seen) == 12:
            break
    assert (
        cutoff == i
        and payments == raw["payments"]
        and groups == list(map(list, sorted(seen)))
    )
    return dict(
        records=raw,
        contacts=len(edges),
        layers=[
            [h for h in sorted(d) if d[h] == k] for k in range(max(d.values()) + 1)
        ],
        tested=len(held),
        triggers=triggers,
        support=support,
        errors=wrong[0],
        refund_only=by_refund,
        distance_only=by_radius,
        origin_errors={str(k): v for k, v in wrong.items()},
    )


def verify(replay=False):
    saved = json.loads(OUT.read_text())
    result = collect(None if replay else saved["records"])
    if result != saved:
        raise ValueError("Contact reconstruction or meeting predictions changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(sys.argv[1:] == ["--replay"]), indent=2))
