"""Trace each extra unit from physical issues, receipts and the enrolled grants."""

import argparse
from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import BYSTANDERS, SOURCES, TASK, WITNESS, read_books, meter

QUERY = 33358336
PILOT = (33363969, 33363974, 33363971)
STOP = 33360900


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def stage(block, roster, tally, source):
    local, sends = read_books(block, roster)
    paid = {}
    received = {}
    outgoing = defaultdict(deque)
    work = [0, 0]
    for u, events in local.items():
        for kind, peer, tag in events:
            assert tag == 0
            tally["entries"][u] += 1
            if kind == "out":
                tally["issues"][u, peer] += 1
                k = (u, peer, tally["issues"][u, peer])
                paid[k] = (tally["entries"][u], tally["clock"][u])
                outgoing[u].append(k)
            else:
                tally["clock"][u] += 1
                tally["intakes"][peer, u] += 1
                k = (peer, u, tally["intakes"][peer, u])
                received[k] = (tally["entries"][u], tally["clock"][u])
                if u in WITNESS and peer == TASK[WITNESS.index(u)]:
                    work[WITNESS.index(u)] += 1
    assert {k for k in paid if k[1] // 2 % 257 != 139} == set(received)
    path = []
    if source is not None:
        current = source
        while outgoing[current]:
            k = outgoing[current].popleft()
            assert k[0] == current
            path.append(k)
            current = k[1]
        assert len(path) == sum(sends.values())
    selected = {
        k: dict(
            payer=k[0],
            payee=k[1],
            ordinal=k[2],
            issue=paid[k],
            receipt=received[k],
            door=roster[str(k[0])][0].index(k[1]),
        )
        for k in paid
        if k[0] in PILOT and k[1] // 2 % 257 != 139
    }
    last = path[-1] if path else None
    terminal = None
    if last in received:
        terminal = dict(
            payer=last[0],
            payee=last[1],
            ordinal=last[2],
            receipt=received[last],
            issue=paid[last],
        )
    return dict(
        path=path,
        terminal=terminal,
        ticks=dict(
            work=work,
            pilot=[
                p
                for p in selected.values()
                if p["payer"] == PILOT[0] and p["payee"] == PILOT[1]
            ],
            side=[p for p in selected.values() if p["payer"] == PILOT[2]],
        ),
        issued=Counter({k[:2]: n for k, n in sends.items()}),
        local=local,
    )


def audit():
    evidence = load(HERE / "books.json.gz")
    recorded = load(HERE.parent / "books.json.gz")
    archive = {
        (r["priority"], *r["turns"], *r["bystanders"], r["mode"]): r
        for r in recorded["exposures"]
        if not r["tagged"]
    }
    inventory = load(HERE.parent / "inventory.json.gz")
    weights, _ = meter(
        inventory["rosters"][0], inventory["support"], inventory["reporters"]
    )
    all_readings = {}
    for r in evidence["exposures"]:
        p, contact = r["priority"], r["contact"]
        a, b = r["turns"]
        x, y = r["bystanders"]
        source, mode = r["source"], r["mode"]
        key = (p, contact, a, b, x, y, source, mode)
        assert key not in all_readings
        roster = evidence["rosters"][p]
        science = archive[(p, a, b, x, y, "blank" if source is None else str(source))]
        assert r["setup"] == science["setup"]
        if mode != "before":
            assert r["steps"]["science"] == science["science"]
        tally = {name: Counter() for name in ("entries", "issues", "clock", "intakes")}
        stage(r["setup"], roster, tally, None)
        steps = ["science", "probe"] if mode != "before" else ["probe", "science"]
        query = {
            "probe": QUERY,
            "before": QUERY,
            "omitted": None,
            "bystander": BYSTANDERS[0][0],
        }[mode]
        sources = dict(science=source, probe=query, pilot=PILOT[0], closing=None)
        stages = {}
        counts = Counter()
        for name in [*steps, "pilot", "closing"]:
            block = r["steps"][name]
            if name != "closing" and sources[name] is None:
                assert not block
            record = stage(block, roster, tally, sources[name])
            stages[name] = record
            counts.update(record["issued"])
        all_readings[key] = dict(
            amounts=counts,
            work={k: r["ticks"]["work"] for k, r in stages.items()},
            summedWork=[
                sum(r["ticks"]["work"][h] for r in stages.values()) for h in range(2)
            ],
            stops={k: r["path"][-1][1] for k, r in stages.items() if r["path"]},
            lengths={k: len(r["path"]) for k, r in stages.items()},
            queryReceipt=stages["probe"]["terminal"],
            pilotInlet={
                k: r["ticks"]["pilot"] for k, r in stages.items() if r["ticks"]["pilot"]
            },
            side={
                k: r["ticks"]["side"] for k, r in stages.items() if r["ticks"]["side"]
            },
            queryPath=[QUERY] + [k[1] for k in stages["probe"]["path"]]
            if query == QUERY
            else [],
            fourthBooks={
                u: [
                    event
                    for name in [*steps, "pilot", "closing"]
                    for event in stages[name]["local"].get(u, [])
                ]
                for u in (*PILOT, TASK[0], STOP)
            },
        )
    summaries = []
    verified = Counter()
    for key, test in all_readings.items():
        p, contact, a, b, x, y, source, mode = key
        if mode != "probe":
            continue
        controls = {
            name: all_readings.get((*key[:-1], name))
            for name in ("omitted", "before", "bystander")
        }
        blank = all_readings[(*key[:6], None, "probe")]
        side_end = TASK[0] if contact else STOP
        stage_name = "probe" if source == QUERY else "pilot"
        assert set(test["side"]) == {stage_name}
        (side,) = test["side"][stage_name]
        assert (side["payee"], side["ordinal"]) == (side_end, 1)
        (inlet,) = test["pilotInlet"][stage_name]
        assert inlet["ordinal"] == 1 and inlet["issue"][1] == int(source == QUERY)
        assert test["queryPath"][1] == (PILOT[0] if source == QUERY else 32670721)
        if source == QUERY:
            assert test["queryPath"][1:5] == [*PILOT, side_end]
        elif source in SOURCES[:2]:
            assert (
                test["stops"]["probe"]
                == {SOURCES[0]: 32670751, SOURCES[1]: 32676876}[source]
            )
            assert set(test["queryPath"]).isdisjoint(PILOT)
        else:
            assert (
                test["lengths"]["probe"] == 21 and test["stops"]["probe"] == WITNESS[b]
            )
        assert test["queryReceipt"]["payee"] == test["stops"]["probe"]
        if source is not None:
            assert test["lengths"]["science"] == 21
            assert test["summedWork"] == controls["omitted"]["summedWork"]
            verify_reverse = controls["before"]
            assert test["amounts"] == verify_reverse["amounts"]
            assert test["summedWork"] == verify_reverse["summedWork"]
            assert test["summedWork"] == blank["summedWork"]
            assert test["fourthBooks"][PILOT[2]] == blank["fourthBooks"][PILOT[2]]
            verified["sourceFlightsAtFixedDose"] += 1
            verified["reverseOrderControls"] += 1
        if controls["bystander"] is not None:
            sham = controls["bystander"]
            assert sham["stops"]["probe"] == 32677317
            assert sham["side"] == controls["omitted"]["side"]
            assert sham["summedWork"] == controls["omitted"]["summedWork"]
            verified["bystanderControls"] += 1
        if p == a == x == y == 0:
            summaries.append(
                dict(
                    contact=contact,
                    second=b,
                    source=source,
                    calibratedSource=weights.get(source, 0)
                    if source is not None
                    else None,
                    queryPath=test["queryPath"],
                    sourceOfSidePayment=stage_name,
                    side=side,
                    inlet=inlet,
                    work=test["work"],
                    summedWork=test["summedWork"],
                    finalProbeReceipt=test["queryReceipt"],
                    omittedProbeWork=controls["omitted"]["summedWork"],
                    reversedSide=controls["before"]["side"]
                    if source is not None
                    else None,
                )
            )
    tagged = load(HERE / "tagged-books.json.gz")
    source_rows = [r for r in evidence["exposures"] if r["mode"] == "probe"]
    assert len(tagged["exposures"]) == len(source_rows)
    tag_total = Counter()
    outputs = []
    drop_tag = bytes(n & 247 for n in range(256))
    for marked, unmarked in zip(tagged["exposures"], source_rows, strict=True):
        assert {k: v for k, v in marked.items() if k != "steps"} == {
            k: v for k, v in unmarked.items() if k != "steps"
        }
        source = marked["source"]
        side_end = TASK[0] if marked["contact"] else STOP
        observations = []
        for name, block in marked["steps"].items():
            plain = unmarked["steps"][name]
            assert set(plain) == set(block)
            assert all(
                bytes.fromhex(raw).translate(drop_tag).hex() == plain[u]
                for u, raw in block.items()
            )
            local, _ = read_books(block, tagged["rosters"][marked["priority"]])
            if name == "science":
                assert all(e[2] == 0 for events in local.values() for e in events)
            if name == "probe":
                outgoing = [e for e in local[QUERY] if e[0] == "out"]
                assert outgoing and outgoing[0][2] == 1
            observations.extend(
                (name, e[2])
                for e in local.get(side_end, [])
                if e[:2] == ("in", PILOT[2])
            )
        expected = ("probe", 1) if source == QUERY else ("pilot", 0)
        assert observations == [expected]
        tag_total[expected[1]] += 1
        if (
            marked["priority"] == 0
            and marked["turns"] == [0, 0]
            and marked["bystanders"] == [0, 0]
        ):
            outputs.append(
                dict(
                    source=source,
                    sideReceiver=side_end,
                    during=expected[0],
                    bit=expected[1],
                )
            )
    return dict(
        preparations=len(all_readings),
        checks=dict(verified),
        example=summaries,
        markedProbe=dict(
            exposures=len(source_rows),
            receivedZero=tag_total[0],
            receivedOne=tag_total[1],
            examples=outputs,
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    result = audit()
    path = HERE / "readings.json"
    text = json.dumps(result, indent=2) + "\n"
    if args.record:
        path.write_text(text)
    assert path.read_text() == text
    print(result["preparations"], result["checks"])
