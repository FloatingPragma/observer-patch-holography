"""Reconstruct all 66 ranges at the enrolled source, including the four-site control."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))


def panels():
    load = SOURCE["load"]
    extended = load(HERE / "books.json.gz")
    earlier = load(SOURCE["RANGE"] / "books.json.gz")
    buyers = earlier["members"]
    sites = [*buyers, 2]
    assert extended["sources"] == earlier["sources"] and len(set(sites)) == 12
    for key, dose, homes, reference, marks, prices in SOURCE["measures"]():
        original = earlier["rows"][key + "/20"][0]["survey"]
        views = extended["rows"][key]["cuts"]
        columns = SOURCE["responses"](
            extended, views["0"], original, True, dose, payers=buyers
        )
        sq = SOURCE["matrix"](columns, dose)
        assert all(sq[edge] == price for edge, price in reference.items())
        assert all(sq[i, j] == sq[j, i] > 0 for i, j in combinations(sites, 2))
        assert all(sq[i, i] == 0 for i in sites)
        for step, view in views.items():
            if int(step):
                late = SOURCE["responses"](
                    extended, view, None, False, dose, payers=buyers
                )
                assert columns[2] == late[2]
        yield key, dose, sites, homes, sq, marks, prices
