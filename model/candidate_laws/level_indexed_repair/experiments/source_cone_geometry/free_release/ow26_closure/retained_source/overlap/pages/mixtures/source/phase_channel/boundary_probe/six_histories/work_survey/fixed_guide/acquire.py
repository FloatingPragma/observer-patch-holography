"""Two individually fixed writer grants with three positions relative to the work survey."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "acquire.py"))
PREP = SURVEY["PREP"]
load = SURVEY["load"]


def capture(width):
    previous = load(HERE.parent / "books.json.gz")[str(width)]
    dates = load(SURVEY["PHASE"] / "dates.json.gz")[str(width)]["tests"]
    landmarks = previous["landmarks"]
    cases = {}

    def visit(rig, cut, source, message, record):
        if (source, message) not in SURVEY["SIX"]["SECTOR"]:
            return
        name = source + "/" + message
        ordinary = dates[name]["ordinary"]
        loc, give = rig["loc"], rig["give"]
        writers = rig["panel"]["writers"]
        assert writers[0] == 25 and str(writers[1]).endswith("576089")
        funders = []
        for i, (h, owner, stamp) in enumerate(ordinary["meters"]):
            side, role = divmod(i, 3)
            actual, slot = divmod(int(cut.page[loc(h), (0, 7)[side]]), 1 << 32)
            assert (
                slot
                and actual == stamp
                and rig["homes"][slot - 1] == owner == writers[side]
            )
            if role == actual - 2:
                funders.append(h)
        assert funders == ordinary["funded"]
        end = give(cut, [h for h in funders for _ in range(16)])
        full = record(cut, end)
        assert full == ordinary["words"]
        settings = {}
        prior = previous["cases"][name]["ordinary"]
        watched = prior["book"]["local"]
        totals = {}
        for mode, early, late in (
            ("late", [], writers),
            ("left", writers[:1], writers[1:]),
            ("right", writers[1:], writers[:1]),
        ):
            before = give(end, early)
            path = record(end, before)
            if early:
                assert str(early[0]) in path
            else:
                assert not path
            cols = {}
            for h in landmarks:
                after = give(before, [h] * 96)
                paid = give(after, late)
                assert all(s.settled and not s.remaining for s in (before, after, paid))
                tape = record(before, after)
                cols[str(h)] = {j: tape.get(j, "") for j in watched}
                if mode == "late":
                    totals[h] = paid
                else:
                    for field in ("hand", "stock", "sent", "credit", "debit"):
                        assert np.array_equal(
                            getattr(paid, field), getattr(totals[h], field)
                        )
            book = dict(
                local={
                    j: [
                        int(getattr(before, f)[loc(int(j))])
                        for f in ("hand", "credit", "debit")
                    ]
                    for j in watched
                },
                columns={"96": cols},
            )
            if mode in ("late", "left"):
                known = prior["book"] if mode == "late" else prior["guide"]["book"]
                assert (
                    book["local"] == known["local"] and cols == known["columns"]["96"]
                )
            settings[mode] = dict(early=early, late=late, path=path, book=book)
        cases[name] = dict(to_z=full[str(landmarks[-1])], settings=settings)

    setup = PREP["capture"](width, on_report=visit)
    assert (
        len(cases) == 6
        and setup["shots"]
        == load(SURVEY["PHASE"] / "books.json.gz")[str(width)]["shots"]
    )
    return dict(landmarks=landmarks, roster=setup["roster"], cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        {str(w): capture(w) for w in (3, 5)}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All six retained preparations and both matched writer grants reproduced on each collar."
    )
