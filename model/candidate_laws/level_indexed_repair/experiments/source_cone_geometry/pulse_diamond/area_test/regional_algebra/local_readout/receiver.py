"""Read two prefix reports in ordinary incoming payments at a third home."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from prefixes import CLASSES, MASKS, MATERIAL, SOURCES, book, load  # noqa: E402
from read import CUT, after_source, incidence, reachable  # noqa: E402

RECEIVER = 5
REPORTS = {
    19: (1, {"03": 1, "04": 2, "05": 3}),
    1079: (3, {"040203": 4, "040502": 8, "050203": 12, "050204": 16}),
}


def decode():
    measured = json.loads((HERE / "prefixes.json").read_text())
    assert measured["groups"][measured["selection"]]["reporters"] == [
        [19, 1],
        [1079, 3],
    ]
    lookup = {}
    for m, (w, v) in measured["readings"].items():
        signature = (REPORTS[19][1][w], REPORTS[1079][1][v])
        answer = next(c for c in CLASSES if int(m) in c)
        assert signature not in lookup or lookup[signature] == answer
        lookup[signature] = answer
    return lookup


def run():
    lookup = decode()
    data = load(HERE / "signals.json.gz")
    original = load(MATERIAL / "paired-1501.json.gz")
    parents = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in parents["sites"].items()}
    out = {}
    eligible = set(sites) - set(REPORTS)
    for label, raw in data.items():
        m, mode = label.split("/")
        m = int(m)
        state = after_source(
            sites, book(parents["modes"]["location"]["runs"][str(m)]["words"])
        )
        observed = book(raw["words"])
        archived = book(original[str(m)]["11+10"])
        assert observed.keys() == archived.keys()
        assert all(
            bytes(w & 7 for w in words) == bytes(w & 7 for w in archived[h])
            for h, words in observed.items()
        )
        records, _, _, issued, received, actions, _ = incidence(state, observed)
        assert all(w >> 3 == 31 for words in archived.values() for w in words)
        for h, mask in ((19, 3), (1079, 28)):
            report = raw["armed"][str(h)]
            size = REPORTS[h][0]
            length = report["freshEntries"]
            assert length >= size and length <= len(observed[h])
            assert report["entry"] == state[h]["debit"] + state[h]["credit"] + length
            assert report["credit"] == state[h]["credit"] + sum(
                (w & 7) >= 3 for w in observed[h][:length]
            )
            assert not any((w >> 3) & mask for w in observed[h][:length])
        pulses = sorted(t for t in issued if t[:2] == (45, 0))
        ticks = [(records[issued[t]][1], records[issued[t]][2]) for t in pulses[7:9]]
        heard = 0
        answers = {}
        pos = None
        first = None
        all_heard = {}
        joint = {}
        for h, entry, credit, op, t, payload in records:
            if op < 3:
                continue
            all_heard[h] = all_heard.get(h, 0) | payload
            if all_heard[h] & 3 and all_heard[h] & 28 and h not in joint:
                joint[h] = received[t]
            if h != RECEIVER:
                continue
            assert records[received[t]][0] == RECEIVER
            heard |= payload
            for reporter, mask in ((19, 3), (1079, 28)):
                if reporter not in answers and payload & mask:
                    answers[reporter] = {
                        "ticket": t,
                        "entry": entry,
                        "credit": credit,
                        "code": payload & mask,
                    }
            if pos is None and len(answers) == 2:
                pos = entry, credit
                first = received[t]
        for reporter, res in answers.items():
            size, codes = REPORTS[reporter]
            word = bytes(w & 7 for w in observed[reporter][:size]).hex()
            assert res["code"] == codes[word]
        assert heard == sum(r["code"] for r in answers.values())
        if mode == "on":
            assert pos and set(answers) == REPORTS.keys()
            eligible &= {h for h, w in all_heard.items() if w & 3 and w & 28}
            value = lookup[tuple(answers[h]["code"] for h in REPORTS)]
            assert m in value
        else:
            assert pos is None and mode.startswith("disable-")
            expected = set(REPORTS) - {int(mode.split("-")[1])}
            assert set(answers) == expected
            value = None
        bounds = {}
        a, b = issued[pulses[7]], received[pulses[8]]
        ancestors = [reachable(n, actions[1]) - {n} for n in (a, b)]
        reporter_cuts = {}
        for h, (n, _) in REPORTS.items():
            obs = [i for i, r in enumerate(records) if r[0] == h][n - 1]
            reporter_cuts[h] = [obs in pred for pred in ancestors]
        early = [
            sum(n in pred for h, n in joint.items() if h not in REPORTS)
            for pred in ancestors
        ]
        if mode == "on" and m in (2, 10):
            assert early == [0, 0]
        if first is not None:
            before, after = reachable(first, actions[1]), reachable(first, actions[0])
            for name, boundary in (
                ("pulse8Issue45", issued[pulses[7]]),
                ("pulse9Receipt66", received[pulses[8]]),
            ):
                bounds[name] = (
                    "boundaryBeforeReport"
                    if boundary in before
                    else ("reportBeforeBoundary" if boundary in after else "unordered")
                )
        out[label] = dict(
            reports=answers,
            firstComplete=pos,
            decoded=value,
            pulseIssueDates=ticks,
            armed=raw["armed"],
            pulseHomesIncomingCodes={h: all_heard[h] for h in (45, 66)},
            pulseBoundaryOrder=bounds,
            positiveReportsBeforeIssueAndReceipt=early,
            reporterPrefixesPrecedeIssueAndReceipt=reporter_cuts,
        )
    assert set(out) == {f"{m}/on" for m in MASKS} | {"10/disable-19", "10/disable-1079"}
    assert len(eligible) == 1255 and min(eligible - SOURCES - {26, 144}) == RECEIVER
    for h in (45, 66):
        assert {
            m for m in MASKS if out[f"{m}/on"]["pulseHomesIncomingCodes"][h] & 28 == 0
        } == {2, 10}
    return {"receiver": RECEIVER, "commonRecipients": len(eligible), "trials": out}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    text = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "receipts.json"
    if args.record:
        dest.write_text(text)
    else:
        assert text == dest.read_text()
