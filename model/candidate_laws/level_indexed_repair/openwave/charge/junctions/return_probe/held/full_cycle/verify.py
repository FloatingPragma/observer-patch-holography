"""Check the selected cycle receipts, funding marks, hidden alternatives and local clocks."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cycle import counts, first_diff, measured_hands, read, trajectory  # noqa: E402


def directions(text):
    return bytes(v & 7 for v in bytes.fromhex(text))


def phase(books, near, priority, hands, grants, whole):
    sent, received = defaultdict(list), defaultdict(list)
    for u, word in enumerate(books):
        issued = 0
        tape = bytes.fromhex(word)
        for x in tape:
            d = x & 7
            if d < 3:
                assert d == hands[u]
                hands[u] = (d + 1) % 3
                issued += 1
                sent[u, near[u][d]].append(x >> 3)
            else:
                assert 3 <= d < 6
                received[priority[u][d - 3], u].append(x >> 3)
        assert 2 * issued - len(tape) == grants[u]
        if whole:
            assert issued % 3 == 0
    assert {k: v for k, v in sent.items() if k[1] < 38} == received


def check():
    forecast = (HERE / "readings.json").read_bytes()
    selected = json.loads(forecast)["selectedCases"]
    trials = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert trials["forecastSHA256"] == sha256(forecast).hexdigest()
    cal = read("calibration.json.gz")
    openings = {(r["seed"], r["reverse"]): r for r in cal["openings"]}
    records = {}
    credits = {}
    for rec in trials["records"]:
        seed, rev, h, d = [rec[k] for k in ("seed", "reverse", "hub", "donor")]
        near, prio = cal["near"], cal["priority"][int(rev)]
        cold = openings[seed, rev]["books"]
        hand = measured_hands(cold, near, prio)
        pred = trajectory(near, prio, hand, d, h)
        phase(
            rec["launch"],
            near,
            prio,
            hand,
            Counter([d] if d is not None else []),
            False,
        )
        post = hand.copy()
        phase(rec["cycle"], near, prio, hand, Counter({h: 162}), True)
        assert hand == post
        launch = directions(rec["launch"][h])
        tape = directions(rec["cycle"][h])
        ends = rec["localEnds"]
        assert len(ends) == 162 and ends[-1] == len(tape)
        words = (
            launch,
            *(tape[a:b] for a, b in zip([0] + ends[:-1], ends, strict=True)),
        )
        assert words == pred and directions(rec["closing"]) == words[1]
        local = bytes.fromhex(cold[h])
        stamps = defaultdict(list)
        date = len(local)
        credit = sum((w & 7) >= 3 for w in local)
        times = []
        for i, w in enumerate(words):
            if i or d == h:
                stamps[date].append(1)
            delta = sum(j >= 3 for j in w)
            times.append([credit, credit + delta])
            credit += delta
            date += len(w)
        stamps[date].append(1)
        assert rec["localAdmissions"] == [[i, ls] for i, ls in stamps.items()]
        key = (seed, rev, h, d)
        assert key not in records
        records[key] = words
        credits[key] = times
    required = {
        (c["seed"], c["reverse"], h, d)
        for c in selected.values()
        for h in c["hubs"]
        for d in c["origins"]
    }
    assert set(records) == required
    findings = {}
    for name, c in selected.items():
        a, b = c["origins"]
        first = None
        details = []
        for h in c["hubs"]:
            ka, kb = ((c["seed"], c["reverse"], h, d) for d in (a, b))
            x, y = records[ka], records[kb]
            diff = first_diff(x, y)
            if diff is not None:
                first = diff if first is None else min(first, diff)
            if name.endswith("aggregateNull"):
                assert x[0] == y[0] and counts(b"".join(x[1:])) == counts(
                    b"".join(y[1:])
                )
            details.append(
                {
                    "hub": h,
                    "firstDistinct": diff,
                    "directionTotalsAcrossCycle": counts(b"".join(x[1:])),
                    "wordsAtFirstDifference": [list(x[diff]), list(y[diff])]
                    if diff is not None
                    else None,
                    "localCreditWindows": [credits[ka][diff], credits[kb][diff]]
                    if diff is not None
                    else None,
                }
            )
        assert first == c.get("firstDifference")
        findings[name] = {**c, "readers": details}
    return {"nativeTrajectories": len(records), "witnesses": findings}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    doc = check()
    data = json.dumps(doc, sort_keys=True, indent=2) + "\n"
    dest = HERE / "witnesses.json"
    if args.record:
        dest.write_text(data)
    assert dest.read_text() == data
    print(
        f"Verified {doc['nativeTrajectories']} native trajectories and all selected comparisons."
    )
