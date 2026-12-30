"""Run the original free flight through collection, then buy a report and a reply."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
a = run_path(str(HERE.parents[1] / "acquire.py"))
lab = a["CLOCK"]["LAB"]
protocol = run_path(str(HERE / "read.py"))


def run():
    chart, _, blank, banks = a["CLOCK"]["specimens"](2)
    buy, pages = a["LIVE"]["purchase"], a["LIVE"]["pages"]
    caught = buy(blank, {268: 1})
    direct = buy(banks["direct"][2], {268: 1})
    delayed = buy(caught, {276: 1})
    old = a["LIVE"]["load"](HERE.parents[1] / "books.json.gz")
    result = {}
    for name, opening in (("caught", caught), ("direct", direct), ("delayed", delayed)):
        flown = buy(opening, {258: 1})
        science = pages(opening, flown, chart)
        assert science == old["cases"][name]["flights"]["258"] and flown.settled
        event = protocol["first_issue"](science, chart)
        result[name] = {}
        for setting, size in (
            ("faithful", protocol["encode"](event)),
            ("inverted", 9 - protocol["encode"](event)),
        ):
            spoken = buy(flown, {281: size})
            reports = pages(flown, spoken, chart)
            heard, _ = protocol["framed"](science["258"] + reports["258"], chart, 258)
            ack_size = protocol["encode"](heard)
            assert spoken.settled
            # Also force the contrary acknowledgement on a copy of the same
            # science and first report. The source must detect the mismatch.
            answer = {}
            for cost in (ack_size, 9 - ack_size):
                finished = buy(spoken, {258: cost})
                answer[str(cost)] = pages(spoken, finished, chart)
            result[name][setting] = {"words": reports, "reply": answer}
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the book.")
    lab["archive"](HERE / "books.json.gz", run(), bool(sys.argv[1:]))
