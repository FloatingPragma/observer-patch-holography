"""Enroll one held neighbour of Z on the existing six-history work survey."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "acquire.py"))
load = SURVEY["load"]
N = 96


def capture(width):
    earlier = load(HERE.parent / "books.json.gz")[str(width)]
    landmarks = earlier["landmarks"].copy()
    z = landmarks[-1]
    extra = next(
        h
        for h in earlier["roster"][str(z)]["doors"]
        if h is not None and h not in landmarks
    )
    landmarks.append(extra)
    cases = {}

    def visit(rig, cut, first, second, record):
        name = f"{first}/{second}"
        if name not in earlier["cases"] or name == "00/00":
            return
        ordinary = earlier["cases"][name]["ordinary"]
        give, loc, mesh = rig["give"], rig["loc"], rig["mesh"]
        watched = sorted(
            set(landmarks)
            | {
                rig["homes"][v]
                for h in landmarks
                for v in mesh.near[loc(h)]
                if v < mesh.sink
            }
        )
        sites = [h for h in ordinary["funded"] for _ in range(16)]
        after = give(cut, sites)
        report = record(cut, after)
        assert report[str(z)] == ordinary["to_z"]
        case = {"to_z": report[str(z)]}
        for mode, bank in (("before", cut), ("ordinary", after)):
            assert bank.settled and not bank.remaining
            assert not record(bank, give(bank, []))
            local = {
                str(h): [
                    int(bank.hand[loc(h)]),
                    int(bank.credit[loc(h)]),
                    int(bank.debit[loc(h)]),
                ]
                for h in watched
            }
            columns = {}
            for h in landmarks:
                end = give(bank, [h] * N)
                assert end.settled and not end.remaining
                tapes = record(bank, end)
                columns[str(h)] = {str(j): tapes.get(str(j), "") for j in watched}
            case[mode] = {"local": local, "columns": columns}
        cases[name] = case

    setup = SURVEY["PREP"]["capture"](width, on_report=visit)
    assert (
        setup["shots"] == load(SURVEY["PHASE"] / "books.json.gz")[str(width)]["shots"]
    )
    assert len(cases) == 6
    return {"stations": landmarks, "roster": setup["roster"], "cases": cases}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        {w: capture(w) for w in (3, 5)}, sort_keys=True, separators=(",", ":")
    ).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Six native work endowments reproduced at all twelve cuts on each collar.")
