"""Trace both 95-to-43 transfers and the receiver's merged order independently."""

import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("oph_triangle_dates", HERE.parent / "read.py")
survey = module_from_spec(spec)
spec.loader.exec_module(survey)
first, GO, OUT, BACK = survey.first, survey.GO, survey.OUT, survey.BACK
SHORT = (95, 66, 43)
LONG = (95, 126, 93, 64, 43)


def chain(logs, route, gate, arm, policy):
    trigger = gate
    hops = []
    for payer, recipient in zip(route, route[1:]):
        selected = trigger
        tag = OUT
        if payer == 64:
            tag = BACK
            if policy == "silent":
                assert not any(e[5] & BACK for rows in logs.values() for e in rows)
                return dict(hops=hops, failure="64 output disabled")
            if policy == "next":
                selected = first(logs[64], "hear", after=trigger[0])
                if selected is None:
                    return dict(hops=hops, failure="64 received no further ticket")
                assert selected[0] == arm["additional64"]
            if policy == "skip":
                selected = first(logs[64], "pay", 43, after=trigger[0])
                if selected is None:
                    return dict(
                        hops=hops, failure="64 made no addressed payment to skip"
                    )
                assert selected[0] == arm["additional64"] and not selected[5] & BACK
                (original_receipt,) = [
                    e for e in logs[43] if e[2:5] == ("hear", 64, selected[4])
                ]
                assert original_receipt[5] == selected[5]
        sent = first(logs[payer], "pay", recipient, mark=tag, after=selected[0])
        if sent is None:
            return dict(hops=hops, failure=f"no eligible {payer} to {recipient} issue")
        received = [r for r in logs[recipient] if r[2:5] == ("hear", payer, sent[4])]
        assert len(received) == 1 and received[0][5] == sent[5]
        actual = received[0]
        accepted = first(logs[recipient], "hear", payer, tag)
        if accepted != actual:
            assert accepted is not None and accepted[0] < actual[0]
            return dict(
                hops=hops,
                failure=f"{recipient} accepted an earlier copied mark",
                early=accepted,
                matched=actual,
            )
        if recipient != 43:
            assert arm["triggers"][str(recipient)] == actual[0]
        hops.append(
            dict(
                payer=payer,
                recipient=recipient,
                trigger=trigger,
                eligible=selected,
                issue=sent,
                receipt=actual,
                wait=sent[1] - trigger[1],
            )
        )
        trigger = actual
    return dict(hops=hops, failure=None)


def read_one(state, arm, policy, rank):
    logs = {h: survey.events(state, h, w) for h, w in survey.book(arm["words"]).items()}
    pulse = [e for e in logs[66] if e[2:4] == ("hear", 45)][rank - 1]
    issue = first(logs[66], "pay", 95, GO, after=pulse[0])
    gate = first(logs[95], "hear", 66, GO)
    assert issue[4:] == gate[4:]
    (launch45,) = [
        e for e in logs[45] if e[2:5] == ("pay", 66, pulse[4]) and e[5] == pulse[5]
    ]
    markers = [
        next((e for e in logs[45] if e[2] == "hear" and e[1] == t), None)
        for t in (1933, 1935)
    ]
    resolved = all(e is not None and e[0] < launch45[0] for e in markers)
    if rank == 9:
        assert resolved
    short, long = (chain(logs, r, gate, arm, policy) for r in (SHORT, LONG))
    starts = [
        line["hops"][0]["issue"] if line["hops"] else None for line in (short, long)
    ]
    same_stamps = all(starts) and starts[0][1] == starts[1][1]
    # In addition to the emission stamps, check that no receipt separates them.
    same_burst = False
    if all(starts):
        lo, hi = sorted(r[0] for r in starts)
        same_burst = not any(lo < e[0] < hi and e[2] == "hear" for e in logs[95])
    assert bool(same_stamps) == same_burst
    output = dict(
        sourcePayers45=[e[3] if e else None for e in markers],
        sourceFixedBeforeLaunch45=resolved,
        rank=rank,
        sourceEntries45=markers,
        triggerReceipt66=pulse,
        start95=gate,
        coDatedLaunch=bool(same_stamps),
        short=short,
        long=long,
    )
    if same_stamps and not (short["failure"] or long["failure"]):
        a, b = (r["hops"][-1]["receipt"] for r in (short, long))
        gap = b[1] - a[1]
        lo, hi = sorted((a[0], b[0]))
        assert gap != 0
        has_issue = any(lo < e[0] < hi and e[2] == "pay" for e in logs[43])
        output.update(
            firstAt43="via 66" if gap > 0 else "via 64",
            longMinusShortAt43=gap,
            separatedByIssueAt43=has_issue,
            waitSignature=[h["wait"] for r in (short, long) for h in r["hops"]],
        )
    return output


def calculate(rank):
    raw = survey.load(HERE / ("books.json.gz" if rank == 8 else "pulse9-books.json.gz"))
    results = {}
    for seed, arms in raw.items():
        original = survey.load(
            (survey.CUT if seed == "1500" else survey.CUT / "nested_sources")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): r for h, r in original["sites"].items()}
        outcomes = results[seed] = {}
        for m, policies in arms.items():
            state = survey.after_source(
                sites, survey.book(original["modes"]["location"]["runs"][m]["words"])
            )
            out = outcomes[m] = {}
            for p, arm in policies.items():
                out[p] = read_one(state, arm, p, rank)
                ref = policies["now"]
                assert (
                    arm["grants"] == ref["grants"]
                    and arm["triggers"] == ref["triggers"]
                    and arm["additional64"] == ref["additional64"]
                )
                assert all(
                    bytes(w & 7 for w in bytes.fromhex(b))
                    == bytes(w & 7 for w in bytes.fromhex(ref["words"][h]))
                    for h, b in arm["words"].items()
                )
            assert (
                out["now"]["sourcePayers45"]
                == out["next" if rank == 8 else "skip"]["sourcePayers45"]
                == out["silent"]["sourcePayers45"]
            )
            altered = out["next" if rank == 8 else "skip"]
            prompt = out["now"]
            assert all(
                r["coDatedLaunch"] and r["short"]["failure"] is None
                for r in out.values()
            )
            assert out["silent"]["long"]["failure"] == "64 output disabled"
            assert all(
                r["firstAt43"] == "via 66" and r["separatedByIssueAt43"]
                for r in (prompt, altered)
            )
            assert prompt["longMinusShortAt43"] == 2 and altered[
                "longMinusShortAt43"
            ] == (2 if rank == 8 else 4)
            for mode in out.values():
                assert (
                    mode["short"]["hops"][-1]["receipt"][:5]
                    == prompt["short"]["hops"][-1]["receipt"][:5]
                )
            first_out = prompt["long"]["hops"][-1]["issue"][4]
            next_out = altered["long"]["hops"][-1]["issue"][4]
            assert next_out[:2] == first_out[:2] and next_out[2] == first_out[2] + int(
                rank == 9
            )
            assert (prompt["sourcePayers45"] == [26, 26]) == (
                rank == 9 and seed == "1500" and m == "11"
            )
        for k in ("now", "next" if rank == 8 else "skip"):
            left, right = (outcomes[m][k] for m in ("10", "11"))
            assert (left["waitSignature"] == right["waitSignature"]) == (
                rank == 8 or seed == "1501"
            )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--pulse", type=int, choices=(8, 9), default=8)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    data = calculate(args.pulse)
    path = HERE / ("readings.json" if args.pulse == 8 else "pulse9-readings.json")
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    for s, arms in data.items():
        for m, ps in arms.items():
            print(
                s,
                m,
                ps["now"]["sourcePayers45"],
                [
                    (
                        k,
                        ps[k]["coDatedLaunch"],
                        ps[k].get("longMinusShortAt43"),
                        ps[k].get("waitSignature"),
                        ps[k]["short"]["failure"],
                        ps[k]["long"]["failure"],
                    )
                    for k in ("now", "next" if args.pulse == 8 else "skip", "silent")
                ],
            )
