"""Reconstruct funding lineages from the two endpoint books of each working payment."""

from collections import Counter, defaultdict


def books(case, sink):
    words = {int(u): v for u, v in case["local"].items()}
    ledger = {}
    sends = {}
    receipts = {}
    open_units = Counter(case["grants"])
    for u, d in words.items():
        credit = d["credit"]
        outgoing = d["debit"]
        balance = open_units[u]
        sent = list(d["sent"])
        local_receipts = Counter()
        events = []
        for b in bytes.fromhex(d["words"]):
            op = b & 7
            before = balance
            if op < 3:
                assert balance > 0
                outgoing += 1
                balance -= 1
                sent[op] += 1
                v = d["near"][op]
                key = (u, op, sent[op])
                sends[key] = (v, len(events), b >> 3)
            else:
                credit += 1
                balance += 1
                v = d["priority"][op - 3]
                side = words[v]["near"].index(u)
                local_receipts[op] += 1
                key = (v, side, words[v]["sent"][side] + local_receipts[op])
                receipts[key] = (u, len(events), b >> 3)
            events.append(
                dict(
                    site=u,
                    version=credit + outgoing,
                    credit=credit,
                    op=op,
                    peer=v,
                    ticket=key,
                    before=before,
                    after=balance,
                )
            )
        assert balance == 0
        ledger[u] = events
    assert set(receipts) == {k for k, (v, _, _) in sends.items() if v != sink}
    for k, (u, _, m) in receipts.items():
        v, _, wire = sends[k]
        assert u == v and wire == m
    return ledger, receipts


def follow(case, sink, launch):
    ledger, receipts = books(case, sink)
    u = launch
    index = 0
    assert case["grants"].count(launch) == 1
    route = []
    probe_used = set()

    def stop(u, index, reason):
        return dict(route=route, end=reason, at=u, event=ledger[u][index])

    while u != sink:
        if index > 0 and ledger[u][index - 1]["after"] > 1:
            return stop(u, index - 1, "probe arrived at occupied holding")
        issue = ledger[u][index]
        if issue["op"] >= 3:
            return stop(u, index, "another receipt before probe debit")
        assert issue["before"] == 1 and issue["after"] == 0
        prior = [
            e
            for e in ledger[u][:index]
            if e["op"] < 3 and e["ticket"] not in probe_used
        ]
        prior_ticket = None
        if prior:
            q = prior[-1]
            v = q["peer"]
            receipt = None if v == sink else ledger[v][receipts[q["ticket"]][1]]
            prior_ticket = dict(issue=q, receipt=receipt)
        probe_used.add(issue["ticket"])
        v = issue["peer"]
        received = None if v == sink else ledger[v][receipts[issue["ticket"]][1]]
        route.append(
            dict(
                issue=issue,
                receipt=received,
                priorOther=len(prior),
                lastPriorOther=prior_ticket,
            )
        )
        if received:
            index = receipts[issue["ticket"]][1] + 1
        u = v
    return dict(route=route, end="collection", at=sink)


def solo_flight(trial, sink):
    books = {int(k): v for k, v in trial["sites"].items()}
    cursor = {u: 0 for u in books}
    words = {u: bytes.fromhex(b["words"]) for u, b in books.items()}
    credits = {u: b["credit"] for u, b in books.items()}
    issues = {u: b["issued"].copy() for u, b in books.items()}
    intake = Counter()
    u = 0
    paid = []
    while u != sink:
        b = books[u]
        w = words[u][cursor[u]]
        side = w & 7
        assert side < 3
        issues[u][side] += 1
        v = b["near"][side]
        cursor[u] += 1
        issue = [u, b["version"] + cursor[u], credits[u], side, issues[u][side]]
        receipt = None
        if v != sink:
            got = words[v][cursor[v]]
            slot = (got & 7) - 3
            assert slot >= 0 and books[v]["incoming"][slot] == u and w >> 3 == got >> 3
            intake[u, side] += 1
            assert intake[u, side] + b["issued"][side] == issues[u][side]
            cursor[v] += 1
            credits[v] += 1
            receipt = [
                v,
                books[v]["version"] + cursor[v],
                credits[v],
                slot,
                issues[u][side],
            ]
        paid.append((issue, v, receipt))
        u = v
    assert all(cursor[u] == len(words[u]) for u in books)
    return paid


def brief(event):
    return {k: event[k] for k in ("site", "peer", "version", "credit", "ticket")}


def source_windows(archive):
    eligible = {}
    fires = []
    for trial in archive["trials"]:
        route = solo_flight(trial, archive["sink"])
        first = next(
            (i for i, (e, v, _) in enumerate(route) if (e[0], v) == (19, 8)), None
        )
        if first is None:
            continue
        g = trial["grant"]
        fires.append(g)
        lo = max(i for i in range(first + 1) if route[i][0][0] == 0)
        hi = next((i + 1 for i in range(first, len(route)) if route[i][1] == 0), None)
        if hi and any(v in (4, 6) for _, v, _ in route[lo:hi]):
            eligible[g] = lo, first, hi, route
    return fires, eligible


def checked_prefix(prefix, solo, archive):
    used = Counter()
    for e, v, receipt in solo:
        used[e[0]] += 1
        if receipt:
            used[v] += 1
    assert {int(k) for k in prefix} == set(used)
    for u, n in used.items():
        b = prefix[str(u)]
        old = archive["sites"][str(u)]
        assert b["words"] == old["words"][: 2 * n]
        assert (
            b["credit"] == old["credit"] and b["credit"] + b["debit"] == old["version"]
        )
        assert (b["sent"], b["near"], b["priority"]) == (
            old["issued"],
            old["near"],
            old["incoming"],
        )


def target_positions(route):
    found = {}
    for k, (e, v, receipt) in enumerate(route, 1):
        if v in (4, 6):
            found.setdefault(v, []).append(
                dict(leg=k, received=receipt[2], ticket=[e[0], e[3], e[4]])
            )
    return found


def suffix_route(trace):
    route = []
    returned = None
    for leg in trace["route"]:
        e, r = leg["issue"], leg["receipt"]
        item = (
            [e["site"], e["version"], e["credit"], *e["ticket"][1:]],
            e["peer"],
            None,
        )
        if r is not None:
            item = item[:2] + ([r["site"], r["version"], r["credit"]],)
        route.append(item)
        if r and r["site"] == 0:
            returned = r
            break
    return route, returned


def investigate(case, pilot, archive, sink):
    lo, first, hi, solo = pilot
    checked_prefix(case["prefix"], solo[: first + 1], archive)
    start = solo[lo][0][2]
    prefix = solo[lo : first + 1]
    expected = [(e[0], e[3], e[4]) for e, _, _ in solo[lo:hi]]
    reference_targets = target_positions(solo[lo:hi])
    result = dict(
        issueAt0=start,
        triggerAt19=solo[first][0],
        triggerLeg=first - lo + 1,
        expectedLegs=hi - lo,
        expectedTargets=reference_targets,
        arms={},
    )
    for mode, local in case["arms"].items():
        deposit = {"funded": [8, 19], "withheld": [8], "mixed": [8, 8]}[mode]
        source = dict(local=local, grants=deposit)
        ledger, _ = books(source, sink)
        if mode == "mixed":
            e = ledger[8][0]
            assert e["before"] == 2
            result["arms"][mode] = dict(
                stopped="two units in same holding at trigger",
                at=brief(e),
                openingSurplus=e["before"],
                certifiedLegs=len(prefix),
            )
            continue
        tracer = follow(source, sink, 8)
        tail, returned = suffix_route(tracer)
        route = prefix + tail
        ids = [(e[0], e[3], e[4]) for e, _, _ in route]
        match_prefix = next(
            (i for i, (a, b) in enumerate(zip(ids, expected)) if a != b),
            min(len(ids), len(expected)),
        )
        equal_tickets = (
            len(ids) == len(expected) == match_prefix and returned is not None
        )
        record = dict(
            certifiedLegs=len(ids),
            commonTicketPrefix=match_prefix,
            exactTicketsThroughReturn=equal_tickets,
            exactPayeesThroughReturn=bool(returned)
            and [v for _, v, _ in route] == [v for _, v, _ in solo[lo:hi]],
            targets=target_positions(route),
        )
        if not returned:
            record["end"] = tracer["end"]
            if tracer.get("event"):
                record["stopped"] = brief(tracer["event"])
        else:
            record["end"] = "return"
            record["returnReceipt"] = brief(returned)
            record["ticks"] = returned["credit"] - start
        home = ledger.get(0, [])
        if mode == "funded":
            ref = follow(source, sink, 19)
            receipts = [
                leg["receipt"] for leg in ref["route"] if leg["issue"]["peer"] == 0
            ]
            record["traceableReferenceReceipts"] = [brief(r) for r in receipts]
            record["referenceTransfersToFirstHome"] = next(
                (
                    i
                    for i, leg in enumerate(ref["route"], 1)
                    if leg["issue"]["peer"] == 0
                ),
                None,
            )
            record["referenceEnd"] = ref["end"]
            if returned:
                intervening = [
                    r
                    for r in home
                    if r["op"] >= 3 and r["version"] < returned["version"]
                ]
                assert len(intervening) + 1 == record["ticks"]
                record["extraHomeReceipts"] = [brief(r) for r in intervening]
                record["allExtraReceiptsIdentified"] = intervening == [
                    r for r in receipts if r["version"] < returned["version"]
                ]
                record["registeredPositive"] = (
                    equal_tickets
                    and record["ticks"] == 2
                    and record["allExtraReceiptsIdentified"]
                )
            else:
                record["registeredPositive"] = False
        else:
            assert (
                equal_tickets
                and record["ticks"] == 1
                and record["targets"] == reference_targets
            )
        result["arms"][mode] = record
    return result


def audit_words(local, sink):
    sent = defaultdict(list)
    received = defaultdict(list)
    for name, rec in local.items():
        u = int(name)
        for word in bytes.fromhex(rec["words"]):
            code = word & 7
            if code < 3:
                sent[(u, rec["near"][code])].append(word >> 3)
            else:
                assert code < 6
                received[(rec["priority"][code - 3], u)].append(word >> 3)
    assert {k: v for k, v in sent.items() if k[1] != sink} == received
    return Counter({k: len(v) for k, v in sent.items()})


def one_path(local, source, sink):
    w = {int(u): bytes.fromhex(v["words"]) for u, v in local.items()}
    pos = Counter()
    route = []
    u = source
    while u != sink:
        word = w[u][pos[u]]
        pos[u] += 1
        slot = word & 7
        assert slot < 3
        v = local[str(u)]["near"][slot]
        route.append([u, v])
        if v != sink:
            inc = w[v][pos[v]]
            pos[v] += 1
            assert 3 <= inc & 7 < 6 and local[str(v)]["priority"][(inc & 7) - 3] == u
            assert inc >> 3 == word >> 3
        u = v
    assert all(pos[u] == len(r) for u, r in w.items())
    return route
