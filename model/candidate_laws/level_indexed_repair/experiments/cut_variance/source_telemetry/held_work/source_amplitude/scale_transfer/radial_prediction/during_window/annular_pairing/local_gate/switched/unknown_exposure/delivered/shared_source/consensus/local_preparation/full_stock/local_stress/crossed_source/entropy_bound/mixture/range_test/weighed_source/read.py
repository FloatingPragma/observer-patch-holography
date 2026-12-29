"""Read the source-blind meter and compare two previously enrolled event clocks."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def read(base):
    source = run_path(str(base.parent / "flights.py"))["SURVEY"]["HERE"]
    assay = run_path(str(source / "paired_gain/reciprocity/source/phase/read.py"))
    sites, homes, gates, potential = assay["meter"](source)
    landmarks = run_path(str(base / "final_issue/calendars/held/read.py"))
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        archive = json.load(f)
    end = run_path(str(base / "read.py"))
    science = {}
    assert len(archive) == 6
    for key, case in archive.items():
        # The source reader takes no truth or source-side book; discard all
        # post-assay echo data until *after* the doses are independently inferred.
        total, uncorrected, weight, _ = assay["readout"](
            case["assay"], sites, homes, gates, potential
        )
        assert weight.denominator == 1 and 0 <= weight <= total
        estimate = {4: total - int(weight), 43: int(weight)}
        assert estimate == {h: case["challenge"].get(str(h), 0) for h in estimate}
        absolute = landmarks["receive_order"](case, sites)
        logs = {
            h: end["decode"](case["words"].get(str(h), ""), case["origins"][str(h)], h)
            for h in (45, 66)
        }
        lines = {h: [r for r in rs if r["peer"] == 111 - h] for h, rs in logs.items()}
        calls = list(end["pair"](lines[45], lines[66]))
        request = got = None
        answer = arr = None
        if len(calls) >= 7:
            request, got = calls[6]
            reply = next(end["pair"](lines[66], lines[45], got["page"]), None)
            if reply:
                answer, arr = reply
        fresh = dict(
            ticket=request["ticket"] if request else None,
            returnTicket=answer["ticket"] if answer else None,
            caller=[request["credit"], arr["credit"]] if arr else None,
            responder=[got["credit"], answer["credit"]] if answer else None,
        )
        assert absolute["exactEnrollment"]
        assert absolute["report"] == dict(
            payerCredit=1957, payee=30, recipientCredit=1895, payload=31
        )
        expected_long = key == "10/off"
        assert fresh == dict(
            ticket=[45, 0, 659],
            returnTicket=[66, 2, 683],
            caller=[1971, 1974 if expected_long else 1973],
            responder=[1988, 1990],
        )
        assert absolute["order"] == (
            "30 before 45" if expected_long else "45 before 30"
        )
        stops = {g: len(bytes.fromhex(case["assay"].get(str(g), ""))) for g in gates}
        stops = {g: n for g, n in stops.items() if n}
        assert stops == ({47: 1} if estimate[4] else {91: 1} if estimate[43] else {})
        science[key] = dict(
            countedAtRim=stops,
            weighed=estimate,
            weightedBoundary=str(uncorrected),
            freshSeventh=fresh,
            totalFreshRequests=len(calls),
            oldEnrollment=absolute,
        )
    return science


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path, default=HERE.parent)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(read(a.base.resolve()), sort_keys=True, indent=2) + "\n"
    dst = HERE / "readings.json"
    if a.record:
        dst.write_text(raw)
    assert dst.read_text() == raw
    print(
        "Verified six same-bank source-blind assays, subsequent direct exchanges and landmark comparisons."
    )
