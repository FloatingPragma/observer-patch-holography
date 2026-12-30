"""Predict both restoring queries and all intervening purchases from the old census."""

from collections import Counter
import gzip
from itertools import islice
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "forecast.py"))
HISTORY = run_path(str(HERE.parents[1] / "survey_geometry/read.py"))
SITES = PRIOR["SITES"]
WARM = tuple(PRIOR["F"]["F"]["LAB"]["WARM"])
QUERY = (0,)*6


def archive_donors(panel):
    """Recover the first actual science purchase from signed books after the common warm-up."""
    area = HERE.parents[1]
    boundary = area.parent
    archived = {
        "plus": area / "plus-books.json.gz",
        "minus": area / "minus-books.json.gz",
        "balanced": boundary.parent / "continuous/books.json.gz",
        "capacity": boundary / "books.json.gz",
        "fixed": boundary / "fixed-books.json.gz",
        "active": boundary / "active-books.json.gz",
    }
    result = {}
    for name, path in archived.items():
        bank = json.loads(gzip.decompress(path.read_bytes()))
        first = list(islice(HISTORY["routes"](panel, bank), len(WARM)+1))
        assert tuple(step[0][0] for step in first[:-1]) == WARM
        assert first[-2][2] == (2,2,2,2)
        result[name] = first[-1][0][0]
    return result


def programs(donors):
    # Opaque ids distinguish repeats; the decoder may only see the centre's own words.
    fixed = ((), (0,), (7,), (33,), (65,), (7,33), (33,7),
             (7,)*8, (65,)*7, (0,)*6, (7,33,65,0)*4,
             (65,7,0,33,65,33,33,7,0,65,7,0,33), (0,7,33,65))
    controls = (("archive-" + key, (u,)) for key,u in donors.items())
    return dict([(f"g{i:02}", seq) for i,seq in enumerate(fixed)] + list(controls))


def predict():
    panel, moves, routes, states, last = PRIOR["census"]()
    donors = archive_donors(panel)
    before = tuple((v+1)%3 for v in (2,2,2,2))
    assert before in states and last[before] == (2,2,2,2)

    def block(start, schedule):
        state = start
        tape = b""
        issues = Counter()
        for u in schedule:
            trace = routes[state,u][0]
            tape += PRIOR["centre_word"](trace,panel)
            issues.update(v for v,_ in trace)
            state = moves[state][u]
        return state, tape, [issues[u] for u in SITES]

    initial, first, _ = block(before,QUERY)
    assert initial == before
    tests = {}
    for name, sequence in programs(donors).items():
        after, interval, issues = block(initial,sequence)
        closed, final, _ = block(after,QUERY)
        assert closed == after
        tests[name] = dict(donors=sequence, purchases=[sequence.count(u) for u in SITES],
                           lastBefore=last[initial], lastAfter=last[after],
                           issues=issues, initialQuery=first.hex(), interval=interval.hex(),
                           finalQuery=final.hex(), centreFunding=sequence.count(0))
    assert tests["g05"]["interval"] == tests["g06"]["interval"] == ""
    assert tests["g05"]["finalQuery"] == tests["g06"]["finalQuery"]
    return dict(sites=SITES, warm=WARM, firstDonors=donors, cases=tests)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions; --freeze creates the numerical registration once.")
    path = HERE/"forecast.json"
    raw = json.dumps(predict(),sort_keys=True,indent=2)+"\n"
    if sys.argv[1:]:
        with path.open("x") as handle:
            handle.write(raw)
    assert path.read_text() == raw
    print("Registered grouped work, local words and both confirming queries on",len(json.loads(raw)["cases"]),"cases.")
