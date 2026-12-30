"""Select working stations strictly from the frozen forecasts and blank receipts."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "read.py"))
load = PREVIOUS["load"]
route = PREVIOUS["recorded_route"]


def last(path, sink):
    return path[-2] if path[-1] == sink else path[-1]


def selections():
    training = load(HERE.parent / "training.json.gz")
    forecasts = load(HERE.parent / "forecasts.json.gz")
    offices = load(HERE.parent.parent / "books.json.gz")
    selected = {}
    for key, setup in training.items():
        roster = {int(u): row for u, row in setup["roster"].items()}
        sink = offices[key]["sink"]
        rows = {}
        for label, (pages, _) in setup["trials"].items():
            s, q, p = map(int, label.split("/"))
            blank = route(p, pages, roster, sink)[0]
            new = forecasts[key][label]["source_only_and_reverse"]
            assert blank[0] == new[0] == p and min(len(blank), len(new)) >= 2
            assert sink not in (blank[1], new[1])
            rows[label] = (
                s,
                q,
                p,
                blank[1],
                new[1],
                last(blank, sink),
                last(new, sink),
                blank[-1] == sink,
                new[-1] == sink,
            )
        selected[key] = rows
    assert sum(map(len, selected.values())) == 192
    return selected


def needed(rows):
    buys = {}
    for s, q, p, b1, n1, b2, n2, *_ in rows.values():
        endpoints = {s, p, b1, n1, b2, n2}
        for arm in ("blank", f"{s}/{q}"):
            buys.setdefault(arm, set()).update(endpoints)
    return buys
