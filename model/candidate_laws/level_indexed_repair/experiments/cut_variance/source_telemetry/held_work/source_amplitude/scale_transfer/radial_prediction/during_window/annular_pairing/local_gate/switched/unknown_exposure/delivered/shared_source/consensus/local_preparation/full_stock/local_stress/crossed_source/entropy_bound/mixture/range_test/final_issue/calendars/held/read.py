"""Compare two enrolled receipts by causal paths through complete local books."""

from argparse import ArgumentParser
from collections import defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REPORT = (15, 2, 667)
REPLY = (66, 2, 683)
REQUEST = (45, 0, 659)


def receive_order(case, sites):
    counters = case["counters"]
    edges = defaultdict(list)
    metadata = {}
    incoming = {}
    sent = {}
    events = {}
    for key, tape in case["words"].items():
        h = int(key)
        credit, version, issued = counters[key]
        issued = issued.copy()
        n_in = {}
        prev = None
        for i, w in enumerate(bytes.fromhex(tape), 1):
            node = (h, version + i)
            if prev:
                edges[prev].append(node)
            prev = node
            d = w & 7
            if d < 3:
                v = sites[h]["near"][d]
                issued[d] += 1
                ticket = (h, d, issued[d])
                assert ticket not in sent
                sent[ticket] = (node, v, w >> 3)
            else:
                assert d < 6
                u = sites[h]["priority"][d - 3]
                side = sites[u]["near"].index(h)
                n_in[u] = n_in.get(u, counters[str(u)][2][side]) + 1
                ticket = (u, side, n_in[u])
                credit += 1
                assert ticket not in incoming
                incoming[ticket] = (node, w >> 3)
            metadata[node] = (credit, ticket)
            if d >= 3 and (
                (h == 30 and credit == 1895) or (h == 45 and credit in (1973, 1974))
            ):
                events[h, credit] = list(ticket)
    for t, (source, peer, payload) in sent.items():
        if peer not in sites:
            assert t not in incoming
            continue
        target, twin = incoming[t]
        assert target[0] == peer and twin == payload
        edges[source].append(target)
    assert sum(r[1] in sites for r in sent.values()) == len(incoming)
    deg = {node: 0 for node in metadata}
    for seq in edges.values():
        for node in seq:
            deg[node] += 1
    queue = deque(node for node, n in deg.items() if n == 0)
    visited = 0
    while queue:
        node = queue.popleft()
        visited += 1
        for dest in edges[node]:
            deg[dest] -= 1
            if not deg[dest]:
                queue.append(dest)
    assert visited == len(metadata)

    def trace(t):
        if t not in incoming:
            return None
        (u, _v, payload), (v, _) = sent[t], incoming[t]
        return dict(
            payerCredit=metadata[u][0],
            payee=v[0],
            recipientCredit=metadata[v][0],
            payload=payload,
        )

    def route(u, v):
        q = deque([u])
        path = {u: None}
        while q and v not in path:
            p = q.popleft()
            for node in sorted(edges[p]):
                if node not in path:
                    path[node] = p
                    q.append(node)
        if v not in path:
            return None
        links = []
        while v != u:
            a = path[v]
            if a[0] != v[0]:
                t = metadata[a][1]
                assert metadata[v][1] == t
                links.append(
                    dict(ticket=t, payerPage=a[1], recipientPage=v[1], **trace(t))
                )
            v = a
        return links[::-1]

    report, reply, request = map(trace, (REPORT, REPLY, REQUEST))
    order = "absent"
    chain = []
    if report and reply:
        start, end = incoming[REPORT][0], incoming[REPLY][0]
        forward, back = route(start, end), route(end, start)
        assert forward is None or back is None
        chain = forward or back or []
        order = (
            "30 before 45" if forward else "45 before 30" if back else "incomparable"
        )
    registered = bool(
        report
        and report == dict(payerCredit=1957, payee=30, recipientCredit=1895, payload=31)
    )
    registered = registered and bool(
        reply
        and reply["payerCredit"] == 1990
        and reply["payee"] == 45
        and reply["payload"] == 31
        and request
        == dict(payerCredit=1971, payee=66, recipientCredit=1988, payload=31)
    )
    wait = (
        reply["recipientCredit"] - request["payerCredit"] if reply and request else None
    )
    return dict(
        report=report,
        reply=reply,
        request=request,
        exactEnrollment=registered,
        ticketAt30Credit1895=events.get((30, 1895)),
        order=order,
        elapsed45=wait,
        oppositeClockTurnaround=(
            reply["payerCredit"] - request["recipientCredit"]
            if reply and request
            else None
        ),
        datedPath=chain,
    )


def run(base):
    src = run_path(str(base.parent / "flights.py"))["SURVEY"]
    sites = next(c[1] for c in src["cases"]() if c[0] == "1500/11/annulus")
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    out = {key: receive_order(row, sites) for key, row in data.items()}
    assert set(out) == {
        f"{m}/{cut}" for m in (10, 11) for cut in ("93", "94", "hold", "96")
    }
    reference = None
    for key, case in data.items():
        # Negative control: everything the framed probe records at 30 up to
        # its enrolled receipt, with the same starting clock and peer ordinals.
        home = case["origins"]["30"]
        local = bytes.fromhex(case["words"]["30"])
        stamp = home["credit"]
        stop = None
        for i, word in enumerate(local, 1):
            if (word & 7) >= 3:
                stamp += 1
                if stamp == 1895:
                    stop = i
                    break
        assert stop == 39
        measured = (home, local[:stop])
        if reference is None:
            reference = measured
        assert measured == reference
        out[key]["identicalLocalProbePrefixAt30"] = stop
    predicted = {2: "45 before 30", 3: "30 before 45"}
    for key, row in out.items():
        outcome = (
            (row["order"] == predicted.get(row["elapsed45"]))
            if row["exactEnrollment"]
            else None
        )
        row["agreesWithRegisteredPrediction"] = outcome
        if key.endswith("/96"):
            assert outcome
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=HERE.parents[2])
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    results = run(a.source.resolve())
    payload = json.dumps(results, sort_keys=True, indent=2) + "\n"
    dest = HERE / "readings.json"
    if a.record:
        dest.write_text(payload)
    assert dest.read_text() == payload
    for key, r in results.items():
        print(
            key,
            r["exactEnrollment"],
            r["elapsed45"],
            r["order"],
            r["agreesWithRegisteredPrediction"],
        )
