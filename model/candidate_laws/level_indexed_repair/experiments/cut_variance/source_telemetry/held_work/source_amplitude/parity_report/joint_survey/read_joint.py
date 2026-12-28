"""Decode both experiments, including the credits and ordinal offsets of the first phase."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_reports import (
    A,
    CUT,
    after_source,
    arm,
    book,
    classes,
    common,
    entropy_response,
    load,
)

sys.path.insert(0, str(HERE.parents[1] / "boundary_survey"))
from read_survey import analyze

MATCH = (0, 9, 1, 8)
ORDERS = ("count-first", "survey-first")


def joined(*segments):
    homes = set().union(*(segment.keys() for segment in segments))
    return {h: b"".join(segment.get(h, b"") for segment in segments) for h in homes}


def survey_records(before, raw):
    paths, entries, issues, receipts = analyze(A, before, raw)
    words = book(raw)
    for h in A:
        diff = 0
        for w in words[h]:
            diff += 1 if w & 7 >= 3 else -1
            assert diff in (0, 1)
        assert diff == 0
    signature, clock_signature, details = [], [], []
    for entrance, (exit_edge, length, first, last) in sorted(paths.items()):
        start, end = entries[issues[first]], entries[receipts[last]]
        signature.append((entrance, exit_edge, length))
        relative = tuple(
            event[2] - before[event[0]]["credit"] for event in (start, end)
        )
        clock_signature.append(relative)
        details.append(
            dict(
                entrance=entrance,
                exit=exit_edge,
                internalIssues=length,
                first=[first, start[2]],
                last=[last, end[2]],
                relativeCredits=relative,
            )
        )
    assert len(signature) == 7 and sum(z[2] for z in signature) == 15
    return tuple(signature), tuple(clock_signature), details


def weight_classes(keys):
    return sorted(
        [sorted(MATCH[i] for i in group) for group in classes([keys[m] for m in MATCH])]
    )


def read():
    archive = load(HERE / "books.json.gz")
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    reports = load(HERE.parent / "reports.json.gz")["1501"]
    surveys = load(HERE.parents[1] / "boundary_survey/books.json.gz")
    verified = json.loads((HERE.parents[1] / "disjoint.json").read_text())["1501"][
        "rows"
    ]
    sites = {int(h): v for h, v in source["sites"].items()}
    exterior = {v for h in A for v in sites[h]["near"] if v not in A}
    assert len(exterior) == 6
    local_books = {k: {h: [] for h in (15, 30)} for k in ORDERS}
    signatures, timed = [], []
    examples, result = {}, {}
    for m in range(16):
        orig = book(source["modes"]["location"]["runs"][str(m)]["words"])
        original = after_source(sites, orig)
        latch = {int(h): v for h, v in archive[str(m)]["sourceReadAt"].items()}
        assert latch == {
            h: original[h]["credit"] + original[h]["debit"] for h in (0, 2, 4, 6)
        }
        ends = []
        for order in ORDERS:
            combo = archive[str(m)][order]
            report, survey = combo["report"], combo["survey"]
            assert survey == surveys[f"1501/{m}"]["A"]
            assert all(
                report[k] == reports[f"{m}/report"][k] for k in ("count", "echo")
            )
            rwords = joined(book(report["count"]), book(report["echo"]))
            swords = book(survey)
            report_first = order == "count-first"
            before_survey = after_source(original, rwords) if report_first else original
            before_report = orig if report_first else joined(orig, swords)
            reading, _ = arm(
                sites, before_report, report, "report", source_balance_at=original
            )
            route, dates, details = survey_records(before_survey, survey)
            assert reading["counts"] == verified[m]["net"][:2]
            if report_first:
                signatures.append(route)
                timed.append(dates)
            else:
                assert route == signatures[m] and dates == timed[m]
            ends.append(combo["retained"])
            # Recompute final excess above the one-resident source banks from the local entries.
            all_words = (
                joined(rwords, swords) if report_first else joined(swords, rwords)
            )
            ledger = Counter(
                {h: 13 + 2 * (h in (15, 30)) for h in map(int, report["fundingCuts"])}
            )
            ledger.update({h: 3 for h in exterior})
            ledger.update(latch.keys())
            assert sum(ledger.values()) == 325
            for h, seq in all_words.items():
                ledger[h] += sum(1 if w & 7 >= 3 else -1 for w in seq)
            assert min(ledger.values()) >= 0
            assert {str(h): v for h, v in ledger.items() if v} == ends[-1]
            for h in (15, 30):
                # Include the actual paid history and every registered local admission.
                # The survey launch grant is bracketing only for its external donors.
                local = joined(orig, all_words)
                marks = [(v, n) for v, ns in report["fundingCuts"][str(h)] for n in ns]
                if h in exterior:
                    survey_mark = before_survey[h]["debit"] + before_survey[h]["credit"]
                    marks.insert(len(marks) if report_first else 0, (survey_mark, 3))
                local_books[order][h].append((local[h], tuple(marks)))
            if m in MATCH:
                examples[f"{m}/{order}"] = dict(
                    counts=reading["counts"],
                    rootCredits=reading["dates"],
                    interfaceTickets=reading["tickets"],
                    routes=details,
                )
        assert ends[0] == ends[1]
    for order, obs in local_books.items():
        individual = [classes(obs[h]) for h in (15, 30)]
        shared = common(*individual)
        pairs = [tuple(verified[m]["net"][:2]) for m in range(16)]
        assert all(len({pairs[m] for m in g}) == 1 for g in shared)
        result[order] = dict(
            individual=[len(g) for g in individual], shared=entropy_response(shared)
        )
    assert weight_classes(signatures) == [sorted(MATCH)]
    assert weight_classes(timed) == [[0, 1], [8, 9]]
    # At home 30 the single exit from 15 can be identified from its own
    # receipt following its survey funding mark. Compare its own raw credit
    # with the local interval from the mark, keeping both signed.
    dated = {}
    for order in ORDERS:
        exits = [
            next(r for r in examples[f"{m}/{order}"]["routes"] if r["exit"] == (15, 30))
            for m in MATCH
        ]
        assert all(r["entrance"] == (1, 4) for r in exits)
        credits = [r["last"][1] for r in exits]
        relative = [r["relativeCredits"][1] for r in exits]
        slope = Fraction(
            sum((-1) ** m.bit_count() * v for m, v in zip(MATCH, credits)), 4
        )
        assert slope == (Fraction(-1, 2) if order == "count-first" else 0)
        assert relative == [1] * 4
        dated[order] = dict(
            placements=MATCH,
            receiptCredits=credits,
            sinceSurveyFunding=relative,
            signedMeanSlope=str(slope),
        )
    assert result["count-first"] == result["survey-first"]
    assert len(result["count-first"]["shared"]["classes"]) == 9
    return dict(
        allArms=len(archive),
        pairedHistories=2 * len(archive),
        fundingPerHistory=325,
        matchedExitsAndLengths=weight_classes(signatures),
        matchedEndpointDates=weight_classes(timed),
        classes=result,
        exitAt30=dated,
        examples=examples,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    data = json.dumps(read(), sort_keys=True, separators=(",", ":")) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(data)
    assert target.read_text() == data
    print(
        "Both reports and every entrance, length, exit, clock and retained balance verified in 32 histories."
    )
