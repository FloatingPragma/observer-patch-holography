"""Certify joint visits of two separately funded units from native local books."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, product
from hashlib import sha256
import json
import gzip
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from engine import Settlement, prepare
from continuation import reserve, advance_reserved

sys.path.insert(0, str(LAW / "observer_trials"))
from tickets import books, follow


def collect(bank, pair, stations):
    run = reserve(bank, pair)
    advance_reserved(run, pair)
    local = {}
    for u in stations:
        before = int(bank.credit[u] + bank.debit[u])
        words = run.words(u)[before:]
        local[str(u)] = dict(
            credit=int(bank.credit[u]),
            debit=int(bank.debit[u]),
            sent=bank.sent[u].tolist(),
            near=bank.near[u].tolist(),
            priority=bank.priority[u].tolist(),
            words=words.tobytes().hex(),
        )
    return dict(grants=list(pair), local=local)


def analyze(case, sink, pauses=None):
    ledger, receipts = books(case, sink)
    issue_at = {
        tuple(event["ticket"]): (u, i)
        for u, records in ledger.items()
        for i, event in enumerate(records)
        if event["op"] < 3
    }

    def follow(source):
        u, i = source, 0
        route = []
        while True:
            issue = ledger[u][i]
            if issue["op"] >= 3 or issue["before"] != 1:
                return route, "mixed"
            key = tuple(issue["ticket"])
            if key not in receipts:
                assert issue["peer"] == sink
                return route, "collected"
            v, j, _ = receipts[key]
            event = ledger[v][j]
            if event["after"] != 1:
                return route, "mixed"
            route.append((v, j))
            u, i = v, j + 1

    pair = case["grants"]
    routes, ends = zip(*(follow(source) for source in pair))
    assert not set(routes[0]).intersection(routes[1])

    def brief(point):
        u, i = point
        event = ledger[u][i]
        return dict(
            station=u,
            credit=event["credit"],
            entry=event["version"],
            ticket=list(event["ticket"]),
            peer=event["peer"],
        )

    @cache
    def past(point):
        # Maximum included index at each station, inclusive. Every local past
        # is a prefix. A newly admitted suffix contributes all its incoming issues.
        included = {}
        todo = [point]
        while todo:
            u, i = todo.pop()
            old = included.get(u, -1)
            if old < i:
                included[u] = i
                for event in ledger[u][old + 1 : i + 1]:
                    if event["op"] >= 3:
                        todo.append(issue_at[tuple(event["ticket"])])
        return included

    def trace_back(point, included):
        # Starting with a sole newly received surplus, reconstruct its previous
        # holder. Every consulted record must already belong to the joint past.
        steps = 0
        while True:
            u, i = point
            assert i <= included[u]
            receipt = ledger[u][i]
            assert receipt["op"] >= 3 and receipt["after"] == 1
            v, j = issue_at[tuple(receipt["ticket"])]
            assert j <= included[v]
            issue = ledger[v][j]
            assert issue["before"] == 1 and issue["op"] < 3
            steps += 1
            if j == 0:
                assert v in pair
                return v, steps
            point = (v, j - 1)

    result = dict(ends=ends)
    joint_cuts = {"exchange": [], "direct": []}
    for label, destinations in [("exchange", pair[::-1]), ("direct", pair)]:
        arrivals = [
            [(leg, pt) for leg, pt in enumerate(path, 1) if pt[0] == dest]
            for dest, path in zip(destinations, routes)
        ]
        hits = sorted(product(*arrivals), key=lambda h: (h[0][0] + h[1][0], h))
        result[label] = dict(visited=bool(hits), joint=None, conflict=None)
        for (leg1, e), (leg2, f) in hits:
            pe, pf = past(e), past(f)
            late = [
                (pt, other[pt[0]])
                for pt, other in [(e, pf), (f, pe)]
                if other.get(pt[0], -1) > pt[1]
            ]
            if late:
                if not result[label]["conflict"]:
                    pt, j = late[0]
                    result[label]["conflict"] = dict(
                        legs=[leg1, leg2],
                        readings=[brief(e), brief(f)],
                        forcedLater=brief((pt[0], j)),
                    )
                continue
            both = {u: max(pe.get(u, -1), pf.get(u, -1)) for u in pe.keys() | pf.keys()}
            holds = {u: ledger[u][j]["after"] for u, j in both.items()}
            assert holds[e[0]] == holds[f[0]] == 1
            assert sum(holds.values()) == 2
            assert trace_back(e, both) == (pair[0], leg1) and trace_back(f, both) == (
                pair[1],
                leg2,
            )
            cuts = dict(
                legs=[leg1, leg2],
                readings=[brief(e), brief(f)],
                eventsInPast=sum(j + 1 for j in both.values()),
                incomparable=f[1] > pe.get(f[0], -1) and e[1] > pf.get(e[0], -1),
            )
            if result[label]["joint"] is None:
                result[label]["joint"] = cuts
            versions = {r["station"]: r["entry"] for r in cuts["readings"]}
            joint_cuts[label].append((tuple(versions[u] for u in pair), cuts))
    if pauses is not None:

        def realized(kind):
            return [(v, c) for v, c in joint_cuts[kind] if v in pauses]

        ex, direct = realized("exchange"), realized("direct")
        result["pausedExchange"] = ex[0][1] if ex else None
        result["pausedRoundTrip"] = next(
            (
                [c, j]
                for v, c in ex
                for w, j in direct
                if all(a < b for a, b in zip(v, w))
            ),
            None,
        )
    return result


def check_pauses(bank, pair, case):
    run = reserve(bank, pair)
    advance_reserved(run, pair, limit=0)
    out = set()
    while not run.settled:
        run.advance(limit=1)
        if all(run.stock[u] == 2 for u in pair):
            out.add(tuple(int(run.debit[u] + run.credit[u]) for u in pair))
    for u0, book in case["local"].items():
        u = int(u0)
        start = book["credit"] + book["debit"]
        assert run.words(u)[start:].tobytes().hex() == book["words"]
    return out


def census(seed):
    bank = Settlement(prepare(level=0, seed=seed, placement=1, stock=4)).advance()
    stations = np.flatnonzero(bank.a.active).tolist()
    assert len(stations) == 38 and np.all(bank.stock[stations] == 1)
    counts = Counter()
    examples = {}
    history = sha256()
    for pair in combinations(stations, 2):
        case = collect(bank, pair, stations)
        row = analyze(case, bank.a.sink)
        if row["exchange"]["joint"]:
            row = analyze(case, bank.a.sink, check_pauses(bank, pair, case))
        counts["nativeExchange"] += bool(row.get("pausedExchange"))
        counts["nativeRoundTrip"] += bool(row.get("pausedRoundTrip"))
        counts["trials"] += 1
        history.update(json.dumps([pair, row], sort_keys=True).encode() + b"\n")
        for label in ("direct", "exchange"):
            arm = row[label]
            counts[label + "BothVisited"] += arm["visited"]
            counts[label + "Joint"] += arm["joint"] is not None
            counts[label + "IncompatibleOnly"] += bool(
                arm["visited"] and not arm["joint"]
            )
        both = all(row[label]["joint"] for label in ("exchange", "direct"))
        counts["bothJoint"] += int(both)
        counts["bothIdentifiedToCollection"] += row["ends"] == (
            "collected",
            "collected",
        )
        for name, condition in [
            ("exchange", row["exchange"]["joint"]),
            ("direct", row["direct"]["joint"]),
            ("both", both),
            ("conflict", row["exchange"]["visited"] and not row["exchange"]["joint"]),
            ("nativeSwap", row.get("pausedExchange")),
            ("nativeRoundTrip", row.get("pausedRoundTrip")),
            ("mixed", row["ends"] == ("mixed", "mixed")),
        ]:
            if condition and name not in examples:
                examples[name] = dict(pair=pair, **row)
    return dict(
        seed=seed,
        opening=bank.fingerprint(),
        counts=dict(counts),
        cases=examples,
        censusSHA256=history.hexdigest(),
    )


def witness(record):
    bank = Settlement(
        prepare(level=0, seed=record["seed"], placement=1, stock=4)
    ).advance()
    stations = np.flatnonzero(bank.a.active).tolist()
    pos = record["cases"]["nativeSwap"]
    pair = tuple(pos["pair"])
    case = collect(bank, pair, stations)
    target = pos["pausedExchange"]
    paths = []
    for source, length in zip(pair, target["legs"]):
        flight = follow(case, bank.a.sink, source)
        assert len(flight["route"]) >= length
        path = []
        for hop in flight["route"][:length]:
            debit, receipt = hop["issue"], hop["receipt"]
            assert debit["before"] == 1 and receipt["after"] == 1
            path.append(
                dict(
                    issuer=debit["site"],
                    station=receipt["site"],
                    door=debit["ticket"][1],
                    ordinal=debit["ticket"][2],
                    debit=debit["version"],
                    paid=debit["credit"],
                    entry=receipt["version"],
                    credit=receipt["credit"],
                )
            )
        paths.append(path)
    assert len(paths[0]) == len(paths[1])
    assert [path[-1]["station"] for path in paths] == list(reversed(pair))
    # This witness needs no metric calibration. Every matched pair of segments
    # has distinct endpoints and this interleaving respects every local version.
    versions = {int(k): v["debit"] + v["credit"] for k, v in case["local"].items()}
    for left, right in zip(*paths):
        assert (
            len({left["issuer"], left["station"], right["issuer"], right["station"]})
            == 4
        )
        for leg in (left, right):
            for u, field in [(leg["issuer"], "debit"), (leg["station"], "entry")]:
                versions[u] += 1
                assert versions[u] == leg[field]
    one_source = []
    for source in pair:
        single = collect(bank, (source,), stations)
        route = follow(single, bank.a.sink, source)
        assert route["end"] == "collection"
        visits = {
            u: [
                hop["receipt"]["credit"]
                for hop in route["route"]
                if hop["receipt"] and hop["receipt"]["site"] == u
            ]
            for u in pair
        }
        # Only one spendable unit is admitted on each of these arms. All its
        # receptions lie on one chain. No two distinct sites can both hold it.
        target_receipt = next(r for r in target["readings"] if r["station"] == source)
        key = str(source)
        prefix_length = (
            target_receipt["entry"] - bank.credit[source] - bank.debit[source]
        )
        local_prefixes = [
            d["local"][key]["words"][: 2 * prefix_length] for d in (single, case)
        ]
        lone_receipt = next(
            (
                hop["receipt"]
                for hop in route["route"]
                if hop["receipt"]
                and hop["receipt"]["site"] == source
                and hop["receipt"]["version"] == target_receipt["entry"]
            ),
            None,
        )
        match = bool(
            lone_receipt
            and lone_receipt["ticket"] == tuple(target_receipt["ticket"])
            and lone_receipt["credit"] == target_receipt["credit"]
        )
        if record["seed"] == 1777:
            assert match and local_prefixes[0] == local_prefixes[1]
        one_source.append(
            dict(
                source=source,
                visits=visits,
                legs=len(route["route"]),
                endpointTicketMatches=match,
                endpointPrefixes=local_prefixes,
                single=single,
            )
        )
    blank = collect(bank, (), stations)
    assert all(not v["words"] for v in blank["local"].values())
    failed_pair = record["cases"]["conflict"]["pair"]
    return dict(
        seed=record["seed"],
        grants=pair,
        routes=paths,
        singleControls=one_source,
        both=case,
        conflict=collect(bank, failed_pair, stations),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = [census(seed) for seed in (1777, 1901)]
    archive = gzip.compress(
        json.dumps([witness(row) for row in result], sort_keys=True).encode(), mtime=0
    )
    archive_path = HERE / "witnesses.json.gz"
    if args.write:
        archive_path.write_bytes(archive)
    else:
        assert gzip.decompress(archive_path.read_bytes()) == gzip.decompress(archive)
    encoded = json.dumps(result, indent=2) + "\n"
    path = HERE / "results.json"
    if args.write:
        path.write_text(encoded)
    else:
        assert path.read_text() == encoded
    for record in result:
        print(
            record["seed"],
            record["counts"],
            {k: v["pair"] for k, v in record["cases"].items()},
        )
