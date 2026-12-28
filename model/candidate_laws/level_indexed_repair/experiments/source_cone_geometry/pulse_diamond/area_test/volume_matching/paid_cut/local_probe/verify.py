"""Verify source and probe contributions to all six paid contact counts at 564."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from read import CUT, after_source, book, incidence, load  # noqa: E402

HOME = 564
NEAR = (493, 491, 643)
MARKS = {1: (493, 2, 675), 2: (643, 0, 662), 4: (491, 2, 652)}


def observe(state, arm):
    words = book(arm["words"])
    rec, _, _, sent, received, _, _ = incidence(state, words)
    after_source(state, words)
    local = [r for r in rec if r[0] == HOME]
    first = {}
    for row in local:
        if row[3] >= 3:
            for bit in MARKS:
                if row[5] & bit:
                    first.setdefault(bit, row)
    assert {str(b): list(r[1:3]) for b, r in first.items()} == arm["firstMarks"]
    if first:
        assert set(first) == set(MARKS)
        assert {b: r[4] for b, r in first.items()} == MARKS
        assert [list(first[b][1:3]) for b in (4, 2, 1)] == [[3976, 1987], [3978, 1988], [3980, 1989]]
        assert list(first[1][1:3]) == arm["opportunity"]
    else:
        assert arm["opportunity"] == [state[HOME]["credit"] + state[HOME]["debit"],
                                      state[HOME]["credit"]]
    contacts = {}
    for r in local:
        t = r[4]
        debit = rec[sent[t]]
        credit = rec[received[t]]
        assert debit[5] == credit[5]
        peer = credit[0] if debit[0] == HOME else debit[0]
        assert peer in NEAR
        contacts[t] = dict(ticket=list(t), payer=debit[0], payerDate=list(debit[1:3]),
                           payee=credit[0], payeeDate=list(credit[1:3]), code=r[5])
    counts = [sum((r["payer"], r["payee"]) == pair for r in contacts.values())
              for pair in [(HOME, n) for n in NEAR] + [(n, HOME) for n in NEAR]]
    return dict(counts=counts, firstCodes={b: r[5] for b, r in first.items()},
                at=arm["opportunity"]), contacts, rec


def diff(a, b):
    return [x-y for x, y in zip(a, b, strict=True)]


def run():
    archive = load(HERE / "books.json.gz")
    original = load(CUT / "nested_sources/books-202-1501.json.gz")
    reference = load(HERE.parent / "signals-first.json.gz")
    sites = {int(h): v for h, v in original["sites"].items()}
    assert tuple(sites[HOME]["near"]) == NEAR
    result, responses = {}, {}
    reception = {}
    states = {}
    for setting, encoded in archive["sources"].items():
        source = book(encoded)
        incidence(sites, source)
        states[setting] = after_source(sites, source)
        if setting != "none":
            old = book(original["modes"]["location"]["runs"][setting]["words"])
            assert source == {h: bytes(w & 7 for w in row) for h, row in old.items()}
        donors = {"10": {0, 9, 4, 1}, "11": {3, 9, 4, 1}, "none": {9, 4, 1}}[setting]
        for h, row in states[setting].items():
            assert row["debit"] - sites[h]["debit"] - (row["credit"] - sites[h]["credit"]) == int(h in donors)
    assert set(states) == {"10", "11", "none"}
    trials = archive["trials"]
    gates = ("none/clear", "none/credit", "none/marked", "10/marked", "11/marked")
    assert set(trials) == {f"{key}/{on}" for key in gates for on in range(2)}
    for key in gates:
        setting, when = key.split("/")
        measures, pair, records = [], [], []
        state = states[setting]
        for flag in range(2):
            arm = trials[f"{key}/{flag}"]
            reading, tickets, rec = observe(state, arm)
            measures.append(reading)
            pair.append(tickets)
            records.append(rec)
            if when == "marked" and setting != "none" and not flag:
                assert arm["words"] == reference[f"{setting}/on"]["words"]
            if when == "credit":
                assert arm == trials[f"none/marked/{flag}"]
        assert measures[0]["at"] == measures[1]["at"]
        assert measures[0]["firstCodes"] == measures[1]["firstCodes"]
        difference = diff(measures[1]["counts"], measures[0]["counts"])
        gained = pair[1].keys() - pair[0].keys()
        assert not pair[0].keys() - pair[1].keys()
        assert len(gained) == 1
        (t,) = gained
        extra = pair[1][t]
        assert extra["payer"] == HOME and extra["payerDate"][0] > measures[1]["at"][0]
        # Check both preparations against the complete paid precursor on 564's
        # local journal rather than treating an equal cutoff credit as matching.
        local_cut = measures[1]["at"][0]
        prefixes = [[r for r in rec if r[0] == HOME and r[1] <= local_cut] for rec in records]
        assert prefixes[0] == prefixes[1]
        peer = extra["payee"]
        code = extra["code"] & 24
        knew = (any(r[0] == peer and r[3] >= 3 and r[1] < extra["payeeDate"][0]
                    and r[5] & code for r in records[1]) if code else None)
        result[key] = dict(probeOff=measures[0], probeOn=measures[1],
                           probeResponse=difference, gainedTicket=extra, payeePreviouslyReceivedSourceCode=knew)
        responses[key] = difference
        first_reports = [next((r for r in rec if r[0] == peer and r[3] >= 3 and r[5] & 24), None)
                         for rec in records]
        result[key]["firstSourceAtPayee"] = [None if r is None else
                                              dict(at=list(r[1:3]), ticket=list(r[4]), code=r[5])
                                              for r in first_reports]
        reception[key] = int(first_reports[1] is not None) - int(first_reports[0] is not None)

    for setting, muted in archive["muted"].items():
        key = f"{setting}/marked"
        full = trials[f"{key}/1"]
        assert muted["opportunity"] == full["opportunity"] and muted["firstMarks"] == full["firstMarks"]
        expected = {h: bytes(w & ~(24 << 3) for w in row) for h, row in book(full["words"]).items()}
        assert book(muted["words"]) == expected
        measure, contacts, rec = observe(states[setting], muted)
        extra = result[key]["gainedTicket"]
        unmarked = contacts[tuple(extra["ticket"])]
        assert unmarked == {**extra, "code": 7} and not any(r[5] & 24 for r in rec)
        result[key]["muted434PaidTicket"] = unmarked
    assert set(archive["muted"]) == {"10", "11"}

    baseline = responses["none/marked"]
    interactions = {s: diff(responses[f"{s}/marked"], baseline) for s in ("10", "11")}
    between = diff(interactions["11"], interactions["10"])
    assert all(x == [0]*6 for x in [*interactions.values(), between])
    assert baseline == [0, 0, 1, 0, 0, 0] and responses["none/clear"] == [0, 1, 0, 0, 0, 0]
    delivery = {s: reception[f"{s}/marked"] - reception["none/marked"] for s in ("10", "11")}
    assert delivery == {"10": 0, "11": 1}
    return dict(contactOrder=[f"564->{n}" for n in NEAR]+[f"{n}->564" for n in NEAR],
                trials=result, sourceInteractions=interactions, placement11Minus10=between,
                sourceReportAt643Interaction=delivery)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    raw = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
