"""Drive matched weighed preparations at their boundary and preserve both signed journals."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
LAB, REST, METER = (OLD[k] for k in ("LAB", "REST", "METER"))
B, INNER, J, D, N, X, Y, Z = (
    OLD[k] for k in ("B", "INNER", "J", "D", "N", "X", "Y", "Z")
)
SMALL = (B, INNER, J, D, N)
LARGE = (*SMALL, X, Y, Z, 32674407, 32674429, 32674423, 32674321, 32674323)
PROG = {"A": (22, -19, -5, 2), "B": (27, -28, -4, 5)}
TURNS = {
    "A": (1, 8, -6, 1, 1, 22, -19, 0, 48, 10, -61, 3, 3),
    "B": (1, 10, -9, 2, 2, 27, -28, 0, 65, 6, -81, 4, 5),
}
DOSE = 141
chart = OLD["P"].chart
ACTIVE = {v for u in LARGE for v in (u, *chart(u))}


def fork(lab, extra):
    return METER["Lab"](
        METER["clone"](lab.b, lab.ids, space=extra, roster=ACTIVE), lab.ids
    )


def survey(lab, crew):
    return {str(u): OLD["buy"](fork(lab, 5), u) for u in crew}


def clear(lab, crew, reverse):
    start = LAB["current"](lab)
    while True:
        order = reversed(crew) if reverse else crew
        jobs = [
            lab.ids[u]
            for u in order
            for _ in range(max(int(lab.b.stock[lab.ids[u]]) - 1, 0))
        ]
        if not jobs:
            return lab.pages(start)
        lab.command(jobs)


def run(lab, crew, amounts, reverse):
    shot = fork(lab, 36000)
    for u, n in amounts.items():
        shot.funds(u, n)
    book = clear(shot, crew, reverse)
    return dict(
        grants={str(u): n for u, n in amounts.items() if n},
        book=book,
        final=survey(shot, crew),
    )


def small(rows, reverse):
    donors = (INNER, J, D, N)
    drives = {
        f"{name}/{sense}": {
            u: DOSE * max(s * w, 0) for u, w in zip(donors, v, strict=True)
        }
        for name, v in PROG.items()
        for sense, s in (("+", 1), ("-", -1))
    }
    doses = {"off": {}} | drives
    result = {}
    for name, (lab, capture) in rows.items():
        lab = fork(lab, 50)
        lab.funds(B, 1)
        initial = survey(lab, SMALL)
        cold = {k: run(lab, SMALL, w, reverse) for k, w in doses.items()}
        result[name] = dict(capture=capture, initial=initial, trials=cold)
        if name == "blank":
            for u in SMALL:
                lab.funds(u, 3)
            warm = clear(lab, SMALL, reverse)
            result["calibration"] = dict(
                warm=warm,
                initial=survey(lab, SMALL),
                trials={k: run(lab, SMALL, w, reverse) for k, w in drives.items()},
            )
    return result


def large(lab, reverse, targets=None):
    lab = fork(lab, 200)
    fill = [u for u in LARGE if lab.b.stock[lab.ids[u]] == 0]
    for u in fill:
        lab.funds(u, 1)
    first = survey(lab, LARGE)
    for u in LARGE:
        lab.funds(u, 3)
    warm = clear(lab, LARGE, reverse)
    initial = survey(lab, LARGE)
    arms = {}

    def field(target):
        return {
            u: 3 * target[u] - sum(target.get(v, 0) for v in chart(u)) for u in LARGE
        }

    background = field(dict.fromkeys(LARGE, 200))
    arms["reference"] = run(lab, LARGE, background, reverse)
    for name, h in (TURNS if targets is None else targets).items():
        funds = field(dict(zip(LARGE, [200 + x for x in h], strict=True)))
        assert sum(funds.values()) == sum(background.values())
        assert all(funds[u] == background[u] == 0 for u in (B, INNER, J, X, Y, Z))
        assert min(funds.values()) >= 0
        arms[name] = run(lab, LARGE, funds, reverse)
        if name == "A":
            control = funds.copy()
            control[max(control, key=control.get)] -= 1
            arms["short"] = run(lab, LARGE, control, reverse)
    return dict(fill=fill, first=first, warm=warm, initial=initial, arms=arms)


def panel(width, priority, reverse):
    base, ids = REST["opening"](width, priority, "normal", True)
    rows = {
        name: LAB["restored"](base, ids, kind, arm)
        for name, kind, arm in (
            ("blank", "flight", ""),
            ("caught", "flight", "B"),
            ("local", "local", "B"),
        )
    }
    names = {int(i): u for u, i in ids.items()}
    charts = {
        str(u): [list(chart(u)), [names.get(int(i)) for i in base.a.priority[ids[u]]]]
        for u in ACTIVE
    }
    return dict(
        charts=charts,
        small=small(rows, reverse),
        large=large(rows["blank"][0], reverse),
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the first archive.")
    runs = {}
    for p in (False, True):
        for s in (False, True):
            for width in (3, 5):
                runs[f"{width}/{int(p)}/{int(s)}"] = panel(width, p, s)
    raw = json.dumps(runs, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Archived both collars, both priorities and both legal service orders.")


if __name__ == "__main__":
    main()
