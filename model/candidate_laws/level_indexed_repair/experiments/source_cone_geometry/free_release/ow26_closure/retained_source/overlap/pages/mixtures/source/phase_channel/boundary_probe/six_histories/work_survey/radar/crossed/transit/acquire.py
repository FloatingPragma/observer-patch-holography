"""Prepay the frozen set of independent pilots at the same W launch cut."""

import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parents[1] / "acquire.py"))
PREP, load = RADAR["PREP"], RADAR["load"]
TRACE = run_path(str(HERE.parents[1] / "read.py"))["trace"]


def programs():
    yield ()
    for p in (1, 3, 4):
        for n in (1, 2, 3, 4, 5, 6, 9, 12):
            yield ((p, n),)
    for p in (3, 4):
        for m, n in product((1, 3, 6), repeat=2):
            yield ((1, m), (p, n))


def capture():
    width = 3
    archive = load(HERE.parents[1] / "books.json.gz")["3"]
    standard = load(RADAR["SURVEY"]["PHASE"] / "dates.json.gz")["3"]["tests"]
    land = archive["landmarks"]
    cases = {}
    for_case = ("01/11", "11/01")

    def visit(rig, cut, s, x, record):
        key = s + "/" + x
        if key not in for_case:
            return
        test = standard[key]["ordinary"]
        give = rig["give"]
        bank = give(cut, [h for h in test["funded"] for _ in range(16)])
        assert record(cut, bank) == test["words"]
        driver = archive["rows"][archive["settings"][key]]["drivers"][0]
        for shot in driver[:13]:
            after = give(bank, [land[0]])
            assert record(bank, after) == shot["query"]["words"]
            bank = after
        path = TRACE(land[0], driver[13]["query"]["words"], archive["roster"])[:6]
        assert path[-1] == land[3] and path[1] == land[2] and len(set(path)) == 6
        names = list(dict.fromkeys([*land, *path]))

        def credits(bank):
            return {str(h): int(bank.credit[rig["loc"](h)]) for h in names}

        books = {}
        for config in programs():
            condition = ",".join(f"{p}x{n}" for p, n in config) or "no_pilot"
            pilots = [land[p] for p, n in config for _ in range(n)]
            shots = {}
            for mode, sites in (("on", [land[0], *pilots]), ("off", pilots)):
                end = give(bank, sites)
                assert end.settled and not end.remaining
                words = record(bank, end)
                if not config and mode == "on":
                    assert words == driver[13]["query"]["words"]
                if not sites:
                    assert not words
                shots[mode] = dict(words=words, end=credits(end))
            books[condition] = shots
        cases[key] = dict(start=credits(bank), route=path, books=books)

    setup = PREP["capture"](width, on_report=visit)
    assert set(cases) == set(for_case) and cases[for_case[0]] == cases[for_case[1]]
    return dict(
        landmarks=land, roster=setup["roster"], histories=for_case, **cases[for_case[0]]
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "The two original date-12 histories reproduce all 43 pilot configurations, both with and without W's query."
    )
