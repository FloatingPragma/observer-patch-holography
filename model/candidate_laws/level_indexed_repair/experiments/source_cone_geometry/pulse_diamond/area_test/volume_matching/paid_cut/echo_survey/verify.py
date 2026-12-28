"""Recover all request/echo readings from the callers' and responders' paid books."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from read import CUT, MATERIAL, after_source, book, incidence, load  # noqa:E402

CUTS = {444: (381, 1, 683), 724: (641, 1, 633)}


def read(state, trial, mode, original):
    words = book(trial["words"])
    rec, _, _, paid, got, _, _ = incidence(state, words)
    local = {}
    for r in rec:
        local.setdefault(r[0], []).append(r)
    report = {(r["caller"], r["kind"]): r for r in trial["events"]}
    additions = {}
    for r in trial["events"]:
        key = (r["home"], r["armedAfter"])
        additions[key] = additions.get(key, 0) | r["bit"]
    for h, rs in local.items():
        mask = 0
        for _, e, _, op, _, b in rs:
            if op < 3:
                assert b == mask
            else:
                mask |= b
            mask |= additions.get((h, e), 0)
    for h, pos in trial["stops"][0].items():
        h = int(h)
        assert (
            state[h]["debit"] + state[h]["credit"] + len(original.get(h, b"")) == pos[0]
        )
        assert (
            list(local[h][len(original[h]) - 1][1:3]) == pos
            if h in original
            else pos[0] == state[h]["debit"] + state[h]["credit"]
        )

    def date(r):
        if not r:
            return None
        h, e, c, _, t, _ = r
        stages = trial["stops"]
        s = next(i for i, stop in enumerate(stages) if stop[str(h)][0] >= e)
        return dict(home=h, entry=e, credit=c, ticket=t, stage=s)

    result = {}
    for j, (caller, anchor) in enumerate(CUTS.items()):
        peer = trial["responders"][str(caller)]
        start = rec[got[anchor]]
        ask = 1 << j
        echo = 4 << j

        def first(h, fn):
            return next((r for r in local[h] if fn(r)), None)

        first_issue = first(
            caller, lambda r: r[1] > start[1] and r[3] < 3 and r[5] & ask
        )
        arrival = first(
            peer,
            lambda r: r[3] >= 3
            and r[5] & ask
            and (mode != "neighbor" or r[4][0] == caller),
        )
        reply = first(peer, lambda r: r[3] < 3 and r[5] & echo)
        heard = first(caller, lambda r: r[3] >= 3 and r[5] & echo)
        direct = first(caller, lambda r: r[3] >= 3 and r[5] & echo and r[4][0] == peer)
        if mode != "blank":
            assert start[1] == report[caller, "ask"]["trigger"]
            assert first_issue
        allowed = mode != "blank" and mode != f"omit{peer}"
        if allowed and arrival:
            assert arrival[1] == report[caller, "reply"]["trigger"]
        else:
            assert (caller, "reply") not in report and not heard
        if heard:
            assert reply and arrival
            assert reply[1] > arrival[1]
        if mode == "neighbor":
            assert rec[got[first_issue[4]]][0] == peer
            assert arrival[4] == first_issue[4]
        result[caller] = dict(
            responder=peer,
            start=date(start),
            firstIssue=date(first_issue),
            requestReceipt=date(arrival),
            firstEchoIssue=date(reply),
            firstIncomingEcho=date(heard),
            firstDirectIncomingEcho=date(direct),
            callerElapsed=[heard[1] - start[1], heard[2] - start[2]] if heard else None,
            directElapsed=[direct[1] - start[1], direct[2] - start[2]]
            if direct
            else None,
            responderBeforeEcho=[reply[1] - arrival[1], reply[2] - arrival[2]]
            if reply
            else None,
        )
    return result


def run(one_grant):
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): r for h, r in native["sites"].items()}
    raw = load(HERE / ("signals-one.json.gz" if one_grant else "signals.json.gz"))
    science = load(MATERIAL / "paired-1501.json.gz")
    out = {}
    for m in (10, 11):
        state = after_source(
            sites, book(native["modes"]["location"]["runs"][str(m)]["words"])
        )
        original = book(science[str(m)]["11+10"])
        protocols = (
            [(f"only{h}/", ("blank", "both")) for h in CUTS]
            if one_grant
            else [("", ("blank", "both", "omit444", "omit724", "neighbor"))]
        )
        for label, modes in protocols:
            blank = book(raw[f"{m}/{label}blank"]["words"])
            for mode in modes:
                q = raw[f"{m}/{label}{mode}"]
                words = book(q["words"])
                assert words.keys() == blank.keys()
                assert all(
                    bytes(w & 7 for w in row) == blank[h] for h, row in words.items()
                )
                r = read(state, q, mode, original)
                if mode.startswith("omit"):
                    for caller in CUTS:
                        if str(r[caller]["responder"]) != mode[4:]:
                            assert r[caller] == out[f"{m}/both"][caller]
                out[f"{m}/{label}{mode}"] = r
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--one-grant", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    text = json.dumps(run(args.one_grant), indent=2, sort_keys=True) + "\n"
    p = HERE / ("records-one.json" if args.one_grant else "records.json")
    if args.record:
        p.write_text(text)
    else:
        assert p.read_text() == text
