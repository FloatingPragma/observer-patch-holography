"""Measure every flight leg on independently restored copies, using one aperture."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
LAB = HERE.parent / "impulse_cycle"
survey = run_path(str(LAB / "survey.py"))["survey"]
read = run_path(str(LAB / "read.py"))


def acquire():
    books = read["load"](HERE / "clocks.json.gz")
    results = {}
    # Both collars contain every watched station. Require identical detector wiring.
    wide = A["openings"](3)
    for key, bank, loc, working, watched in A["openings"](2):
        other, bk, where, work, watch = next(wide)
        assert (other, work, watch) == (key, working, watched)
        for h in watched:
            i, j = loc[h], where[h]
            assert (bank.stock[i], bank.hand[i]) == (bk.stock[j], bk.hand[j])
            if h in working:
                assert list(bank.near[i]) == [loc[p] for p in A["P"]["chart"](h)]
                assert list(bk.near[j]) == [where[p] for p in A["P"]["chart"](h)]
        path = read["free_path"](books[key]["shots"]["0"], 1950)
        if path[-1] != 1950:
            continue
        assert set(path) <= set(working)
        result = {}
        for dose in (96, 384):
            for buyer in [None, *sorted(set(path))]:
                pages = survey(bank, working, watched, loc, buyer, dose)
                result[f"{dose}/{buyer}"] = {
                    str(h): book for h, book in pages.items() if book
                }
        results[key] = result
        print("Purchased on", key, flush=True)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    A["archive"]("survey", acquire())
