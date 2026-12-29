"""Committed source grants, original stage records, and their independently paid endpoints."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
switched = run_path(str(HERE.parent / "read.py"))
reader, lab = switched["read"], switched["lab"]
callers = (13, 41, 43, 89)


def cases():
    fresh = reader["load"](HERE.parents[3] / "fresh-remote-books.json.gz")
    archive = reader["load"](HERE.parent / "books.json.gz")
    for seed in (1504, 1500, 1505):
        src = lab["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        cold = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for site in cold.values() for v in site["near"] if v not in cold}
        cuts = list(reader["rims"](cold, sink))
        gates = sorted({v for _, v in cuts[8][1]})
        arms = ("balanced", "opposed") if seed == 1505 else switched["arms"]
        for mask in range(16):
            prior = src["modes"]["location"]["runs"][str(mask)]["words"]
            start = reader["after_source"](cold, reader["book"](prior))
            for arm in arms:
                key = f"{seed}/{mask}/{arm}"
                if seed == 1505:
                    raw = fresh["books"][key] | fresh["early"][key + "/during"]["tapes"]
                else:
                    raw = archive[key]
                yield key, cold, cuts, gates, prior, start, raw
