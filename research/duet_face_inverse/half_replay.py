"""Descriptive prefix reuse of original native bytes. No new random draws."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from .audit import verify_survey
from .design import STOPS, check
from .half import DESIGNS
from .native import encode, histogram, public
from .reader import infer, neutral_check

HERE = Path(__file__).parent


def truncate(folder, index, rows, draws):
    reports = []
    for row in rows:
        h,n = row["home"], row["stop"]
        raw = (folder/f"neutral-{index}-{h}-{n}").read_bytes()
        m = draws[STOPS.index(n)]
        check(sha256(raw).hexdigest() == row["digest"], "altered source stream")
        reports.append(dict(home=h, stop=n, **histogram(raw[:m], m)))
    table = public(reports)
    table["draws"] = list(draws)
    return table, reports


def replay(folder, *, designs=None):
    source = json.loads((HERE/"measurement.json").read_bytes())
    original = json.loads((HERE/"sealed.json").read_bytes())
    check(sha256(encode(original)).hexdigest() == source["sealed_sha256"], "original seal")
    out = {}
    for i,run in enumerate(source["runs"]):
        verify_survey(folder, i, run["survey"])
    if designs is None:
        designs = DESIGNS
    for name,draws in designs.items():
        runs = []
        for i,run in enumerate(source["runs"]):
            table, reports = truncate(folder, i, run["survey"], draws)
            reading = infer(table, draws=draws)
            flags = neutral_check(run["truth"], table["counts"], draws=draws)
            same = reading == original[i]
            runs.append(dict(survey=reports, true_flags=flags, matches_original=same,
                             survivor_count=len(reading["compatible"]),
                             examined=reading["examined"], unresolved=reading["unresolved"],
                             changed_reading=None if same else reading))
        launches = sum(sum(r["counts"]) for run in runs for r in run["survey"])
        exchanges = sum(sum(r["counts"])*r["stop"] for run in runs for r in run["survey"])
        check(len(runs) == 3 and launches == 15*sum(draws), "incomplete replay")
        out[name] = dict(draws=draws, launches=launches, exchanges=exchanges, runs=runs)
    return out


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2))
