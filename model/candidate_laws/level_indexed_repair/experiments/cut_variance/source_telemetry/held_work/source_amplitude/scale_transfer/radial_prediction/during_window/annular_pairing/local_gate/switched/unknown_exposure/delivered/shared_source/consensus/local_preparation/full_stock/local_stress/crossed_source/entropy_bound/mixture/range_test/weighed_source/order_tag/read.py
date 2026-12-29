"""Classify the two independently weighed sources by the order of two settled receipts."""

from argparse import ArgumentParser
from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def causal_graph(case, sites, hidden):
    onward = {}
    got = {}
    sent = {}
    dates = {}
    for text, tape in case["words"].items():
        h = int(text)
        if h in hidden:
            continue
        credit, start, issued = case["counters"][text]
        issued = issued.copy()
        count = {}
        for n, b in enumerate(bytes.fromhex(tape), start + 1):
            node = (h, n)
            onward[node] = []
            if n > start + 1:
                onward[h, n - 1].append(node)
            op = b & 7
            if op < 3:
                v = sites[h]["near"][op]
                issued[op] += 1
                ticket = (h, op, issued[op])
                assert ticket not in sent
                sent[ticket] = (node, v, b >> 3)
            else:
                assert op < 6
                u = sites[h]["priority"][op - 3]
                k = sites[u]["near"].index(h)
                if u in hidden:
                    # A hidden issuer cannot certify a crossed edge. The target at
                    # 66 still has its independently counted receiver-local prefix.
                    initial = case["receiptStarts"][str(h)] if (h, u) == (66, 43) else 0
                else:
                    initial = case["counters"][str(u)][2][k]
                count[u] = count.get(u, initial) + 1
                ticket = (u, k, count[u])
                credit += 1
                assert ticket not in got
                got[ticket] = (node, b >> 3)
            dates[node] = (credit, ticket)
    for ticket, (issuer, v, payload) in sent.items():
        if v not in sites or v in hidden:
            assert ticket not in got
            continue
        receiver, value = got[ticket]
        assert receiver[0] == v and payload == value
        onward[issuer].append(receiver)
    assert sum(t[0] not in hidden for t in got) == sum(
        v in sites and v not in hidden for _, v, _ in sent.values()
    )
    degree = dict.fromkeys(onward, 0)
    for row in onward.values():
        for node in row:
            degree[node] += 1
    pending = deque(node for node, n in degree.items() if not n)
    seen = 0
    while pending:
        x = pending.popleft()
        seen += 1
        for y in onward[x]:
            degree[y] -= 1
            if not degree[y]:
                pending.append(y)
    assert seen == len(degree)
    return onward, got, sent, dates


def chain(onward, start, goal):
    q = deque([start])
    prev = {start: None}
    while q and goal not in prev:
        node = q.popleft()
        for y in onward[node]:
            if y not in prev:
                prev[y] = node
                q.append(y)
    if goal not in prev:
        return None
    path = []
    h = goal
    while prev[h] is not None:
        before = prev[h]
        if h[0] != before[0]:
            path.append((before, h))
        h = before
    return path[::-1]


def resolve(case, sites, targets):
    graph, received, paid, dates = causal_graph(case, sites, set())
    readings = []
    for t, h in targets:
        if t not in received:
            readings.append(dict(status="missing"))
            continue
        node, tag = received[t]
        from_node, payee, payload = paid[t]
        status = (
            "matched"
            if node[0] == h and tag == payload == 31
            else "wrong recipient or payload"
        )
        readings.append(
            dict(
                status=status,
                ticket=t,
                payerPage=from_node[1],
                payerCredit=dates[from_node][0],
                recipient=node[0],
                recipientPage=node[1],
                recipientCredit=dates[node][0],
                payload=tag,
            )
        )
    out = dict(events=readings)
    for name, hidden in (("complete", set()), ("sourceRegistersWithheld", {4, 43})):
        if not all(r["status"] == "matched" for r in readings):
            out[name] = dict(order="unenrolled", chain=[])
            continue
        if hidden:
            # Actually remove both source books and opening counters before decoding.
            trimmed = dict(
                words={h: w for h, w in case["words"].items() if int(h) not in hidden},
                counters={
                    h: v for h, v in case["counters"].items() if int(h) not in hidden
                },
                receiptStarts=case["receiptStarts"],
            )
            graph, masked, _, dates = causal_graph(trimmed, sites, hidden)
            assert all(masked[t] == received[t] for t, _ in targets)
        a, b = [received[t][0] for t, _ in targets]
        fwd, back = chain(graph, a, b), chain(graph, b, a)
        assert not (fwd and back)
        label = "A before B" if fwd else "B before A" if back else "incomparable"
        out[name] = dict(
            order=label,
            chain=[
                dict(
                    ticket=dates[x][1],
                    fromHome=x[0],
                    toHome=y[0],
                    payerPage=x[1],
                    recipientPage=y[1],
                    payerCredit=dates[x][0],
                    recipientCredit=dates[y][0],
                )
                for x, y in (fwd or back or [])
            ],
        )
    return out


def read(base):
    survey = run_path(str(base.parent / "flights.py"))["SURVEY"]["HERE"]
    measuring = run_path(str(survey / "paired_gain/reciprocity/source/phase/read.py"))
    sites, homes, gates, potential = measuring["meter"](survey)
    targets = [
        ((26, sites[26]["near"].index(45), 656), 45),
        ((43, sites[43]["near"].index(66), 658), 66),
    ]
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        archive = json.load(f)
    assert set(archive) == {
        f"{m}/{s}/{h}" for m in (10, 11) for s in ("93", "94", "hold") for h in (4, 43)
    }
    results = {}
    seen = {"complete": 0, "sourceRegistersWithheld": 0}
    for key, case in sorted(archive.items()):
        # Neither funding nor echo records enter this independent source estimate.
        total, raw, weight, _ = measuring["readout"](
            case["assay"], sites, homes, gates, potential
        )
        assert total == 1 and weight in (0, 1)
        source = 43 if weight else 4
        pred = "A before B" if source == 4 else "B before A"
        row = resolve(case, sites, targets)
        assert case["challenge"] == {str(source): 1}
        for name in seen:
            row[name]["correct"] = row[name]["order"] == pred
            seen[name] += row[name]["correct"]
        row.update(weighedSource=source, uncorrectedWeightedExits=str(raw))
        results[key] = row
    assert seen == dict(complete=12, sourceRegistersWithheld=8)
    excluded = {
        k
        for k, row in results.items()
        if row["sourceRegistersWithheld"]["order"] == "incomparable"
    }
    assert excluded == {"10/93/4", "10/94/4", "10/hold/4", "11/93/4"}
    for cut in ("94", "hold"):
        assert all(
            [r["recipientCredit"] for r in results[f"10/{cut}/{h}"]["events"]]
            == [1976, 1992]
            for h in (4, 43)
        )
    return dict(results=results, correct=seen)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    raw = (
        json.dumps(
            read((a.base or HERE.parents[1]).resolve()), sort_keys=True, indent=2
        )
        + "\n"
    )
    out = HERE / "readings.json"
    if a.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print("Verified 12 held source classifications and four loss-of-coverage controls.")
