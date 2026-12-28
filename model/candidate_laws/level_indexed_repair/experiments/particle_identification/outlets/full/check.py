"""Count exits on the working receiver before scoring against the physical outlet book."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run import chart, priorities, drain, PAYER, RECEIVER, COLLECTOR


def entries(cases, home):
    counts = Counter()
    result = []
    credit = 0
    for n, case in enumerate(cases, 1):
        for w in bytes.fromhex(case["words"].get(str(home), "")):
            side = w & 7
            counts[side] += 1
            if side < 3:
                peer = chart(home)[side]
                payer, paying_side = home, side
            else:
                peer = priorities(home)[side - 3]
                payer, paying_side = peer, chart(peer).index(home)
                credit += 1
            result.append(
                dict(
                    entry=len(result) + 1,
                    clock=credit,
                    receipt=side >= 3,
                    peer=peer,
                    ticket=[payer, paying_side, counts[side]],
                    mask=w >> 3,
                    exposure=n,
                )
            )
    return result


def solo(case):
    tape = {int(k): bytes.fromhex(v) for k, v in case["words"].items()}
    cursor = Counter()
    moves = 0
    u = PAYER
    while True:
        issue = tape[u][cursor[u]]
        cursor[u] += 1
        side = issue & 7
        assert side < 3
        peer = chart(u)[side]
        moves += 1
        if drain(peer // 2):
            assert case["terminal"] == [[u, side, peer]]
            break
        receive = tape[peer][cursor[peer]]
        cursor[peer] += 1
        assert (receive & 7) == 3 + priorities(peer).index(
            u
        ) and issue >> 3 == receive >> 3
        u = peer
    assert all(cursor[u] == len(b) for u, b in tape.items())
    return dict(payments=moves, outlet=u, terminal=peer)


def clean(e):
    return {k: v for k, v in e.items() if k != "exposure"}


def analyze():
    raw = (HERE / "books.json.gz").read_bytes()
    d = json.loads(gzip.decompress(raw))
    results = {}
    visible = {}
    totals = {}
    for name, cases in d["arms"].items():
        receiver = entries(cases, RECEIVER)
        visible[name] = list(map(clean, receiver))
        marks = [e for e in receiver if e["receipt"] and e["peer"] == PAYER]
        predict = (
            marks[3]["ticket"][2] - marks[0]["ticket"][2] if len(marks) >= 4 else None
        )
        # Reveal the sealed book only after 184's forecast is fixed.
        hidden = entries(cases, PAYER)
        from_payer = [e for e in hidden if not e["receipt"] and e["peer"] == RECEIVER]
        assert [(e["ticket"], e["mask"]) for e in from_payer] == [
            (e["ticket"], e["mask"]) for e in marks
        ]
        all_exits = [
            e for e in hidden if not e["receipt"] and e["peer"] == 2 * COLLECTOR + 1
        ]
        totals[name] = defaultdict(bytearray)
        for case in cases:
            for u, words in case["words"].items():
                totals[name][u].extend(bytes.fromhex(words))
        stats = dict(
            receivedMarkers=len(marks),
            localExits=len(all_exits),
            payments=sum(sum((w & 7) < 3 for w in b) for b in totals[name].values()),
            forecast=predict,
            visitedWorking=len(totals[name]),
            totalExits=sum(len(c["terminal"]) for c in cases),
        )
        if predict is not None:
            lo, hi = from_payer[0]["entry"], from_payer[3]["entry"]
            inside = [e for e in all_exits if lo < e["entry"] < hi]
            assert len(inside) == predict == 3
            stats.update(
                markers=[clean(marks[i]) for i in (0, 3)],
                markerIssues=[lo, hi],
                exits=[clean(e) for e in inside],
            )
        if name in ("single", "serial"):
            traced = [solo(c) for c in cases]
            stats["identifiedIsolatedPaths"] = traced
            if predict is not None:
                grants = [e["exposure"] for e in inside]
                assert all(traced[i - 1]["outlet"] == PAYER for i in grants)
                stats["terminalReleases"] = grants
        results[name] = stats
    left, right = visible["batch"], visible["serial"]
    assert len(left) == len(right)
    diff = next(
        (dict(batch=a, serial=b) for a, b in zip(left, right, strict=True) if a != b),
        None,
    )
    xb, xs = totals["batch"], totals["serial"]
    assert xb.keys() == xs.keys() and all(
        Counter(w) == Counter(xs[u]) for u, w in xb.items()
    )
    assert set(totals["single"]) == {str(PAYER)} and not totals["sham"]
    return dict(
        booksSHA256=sha256(raw).hexdigest(),
        formerOutletFirstPayment=d['formerOutletFirstPayment'],
        arms=results,
        firstReceiverDifference=diff,
        numberOfSitesWithDifferentOrder=sum(w != xs[u] for u, w in xb.items()),
        verifiedPhysicalSides=d["geometry"]["sharedPhysicalPatchSides"],
    )


if __name__ == "__main__":
    out = json.dumps(analyze(), indent=2) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(out)
    else:
        assert path.read_text() == out
    print(
        "Verified sealed counts, three isolated lineages and the first detector difference."
    )
