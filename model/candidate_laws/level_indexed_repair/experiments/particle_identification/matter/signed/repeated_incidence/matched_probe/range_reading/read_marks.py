"""Read the first native question and reply from the two endpoint journals."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))


def first(words, slot_type, required):
    credit = 0
    for version, byte in enumerate(bytes.fromhex(words), 1):
        incoming = byte % 8 >= 3
        credit += incoming
        if incoming == slot_type and byte // 8 == required:
            return dict(credit=credit, version=version, slot=byte % 8, message=required)
    return None


def check():
    certificate = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    archive = json.loads(gzip.decompress((HERE / "marked-books.json.gz").read_bytes()))
    settings = {}
    assert len(archive) == 96
    silent, blank, echoed = 0, 0, 0
    enrolled = set()
    for trial in archive:
        c, m = trial["caller"], trial["reflector"]
        width, g, priority, n, admitted = [
            trial[k] for k in ("collar", "guide", "priority", "dose", "markedReflector")
        ]
        condition = (width, g, priority, c, n, admitted)
        assert condition not in enrolled
        enrolled.add(condition)
        assert n in (0, 384, 768) and admitted in (True, False)
        case = certificate[str(width)]
        assert {c, m} == {case["route"][0], case["route"][-1]}
        assert set(trial["books"]) == set(map(str, case["route"]))
        roster, original = next(
            (p["roster"], t)
            for p in case["panels"]
            for t in p["trials"]
            if (p["guide"], p["priority"], t["caller"], t["dose"])
            == (g, priority, c, n)
        )
        for u, encoded in trial["books"].items():
            assert bytes(b % 8 for b in bytes.fromhex(encoded)) == bytes(
                b % 8 for b in bytes.fromhex(original["books"][u])
            )
        caller, mirror = [trial["books"][str(node)] for node in (c, m)]
        start = first(caller, False, 1)
        question = first(mirror, True, 1)
        response = first(mirror, False, 3)
        returned = first(caller, True, 3)
        assert not first(caller, True, 2)
        if not n:
            assert not any((start, question, response, returned))
            assert all(not words for words in trial["books"].values())
            blank += 1
            continue
        assert start and start["credit"] == 0 and question and question["version"] == 1
        if not admitted:
            assert not response and not returned
            silent += 1
            continue
        assert response and response["version"] == 2 and returned
        echoed += 1
        reply_payer = roster[str(c)][1][returned["slot"] - 3]
        request_payer = roster[str(m)][1][question["slot"] - 3]
        route = (
            case["route"] if c == case["route"][0] else list(reversed(case["route"]))
        )
        itinerary = reader["Records"](trial["books"], roster).echo(route, 1, 1)
        request = itinerary["legs"][len(route) - 2]
        answer = dict(
            caller=c,
            reflector=m,
            guide=g,
            priority=priority,
            callerStart=start,
            reflectorReceipt=question,
            reflectorFirstJointIssue=response,
            callerFirstJointReceipt=returned,
            questionPayer=request_payer,
            replyPayer=reply_payer,
            registeredOutwardGivesFirstQuestion=(
                request["receiptVersion"] == question["version"]
                and request["u"] == request_payer
            ),
            registeredReturnGivesFirstReply=itinerary["legs"][-1]["receiptVersion"]
            == returned["version"],
        )
        key = (c, priority, g)
        assert settings.setdefault(key, answer) == answer
    assert len(settings) == 8 and silent == blank == echoed == 32
    probe, source = certificate["5"]["route"][0], certificate["5"]["route"][-1]
    for caller, priority, expected in (
        (probe, 0, [62, 62]),
        (probe, 1, [64, 63]),
        (source, 0, [61, 53]),
        (source, 1, [60, 54]),
    ):
        pair = [settings[caller, priority, guide] for guide in (0, 1)]
        assert [x["callerFirstJointReceipt"]["credit"] for x in pair] == expected
        assert all(x["registeredOutwardGivesFirstQuestion"] for x in pair)
        assert all(x["reflectorFirstJointIssue"]["credit"] == 1 for x in pair)
    same = [settings[probe, 0, guide] for guide in (0, 1)]
    assert all(
        x["replyPayer"] == 32674305 and x["callerFirstJointReceipt"]["version"] == 182
        for x in same
    )
    return dict(
        nativeTrials=len(archive),
        noPulseTrials=blank,
        paidUnmarkedMirrors=silent,
        markedEchoes=echoed,
        settings=[settings[key] for key in sorted(settings)],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    result = check()
    path = HERE / "marked-readings.json"
    out = json.dumps(result, indent=2) + "\n"
    if args.record:
        path.write_text(out)
    assert path.read_text() == out
    for z in result["settings"]:
        print(
            z["caller"],
            z["priority"],
            z["guide"],
            z["callerFirstJointReceipt"]["credit"],
            z["registeredOutwardGivesFirstQuestion"],
            z["registeredReturnGivesFirstReply"],
        )
