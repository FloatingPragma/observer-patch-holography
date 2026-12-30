"""Blindly calibrate a held polarity by three neighbours and restore a 47-capture cycle."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "acquire.py"))
SMALL, LARGE, LAB, REST, OLD, B, INNER, J, D, N = [
    SOURCE[k]
    for k in ("SMALL", "LARGE", "LAB", "REST", "OLD", "B", "INNER", "J", "D", "N")
]
TURNS = SOURCE["TURNS"]
HELD = tuple(2 * b - 3 * a for a, b in zip(TURNS["A"], TURNS["B"], strict=True))
PROG = (-12, 1, 7, 4)


def prepare(original, kind, faces, reverse):
    """Commission the requested phases while the original mobile work stays parked."""
    lab = SOURCE["fork"](original, 160)
    real = kind in ("caught", "double", "restored", "withdrawn", "fresh")
    if real:
        lab.park(B)
    lab.funds(B, 1)  # one equal resident at the working aperture
    setup = LAB["current"](lab)
    for u, v in zip(SMALL, faces, strict=True):
        while lab.b.near[lab.ids[u], lab.b.hand[lab.ids[u]]] != lab.ids[v]:
            lab.funds(u, 1)
            lab.command([lab.ids[u]])
            lab.park(lab.ticket(u)[1])
    steering = lab.pages(setup)
    before = SOURCE["survey"](lab, SMALL)
    assert [before[str(u)]["ticket"][1] for u in SMALL] == faces
    if real and kind != "withdrawn":
        lab.b.stock[lab.b.a.sink] -= 1
        lab.funds(B, 1)
    if kind == "double":
        lab.funds(B, 1)
    if kind == "restored":
        lab.park(B)
        lab.b.stock[lab.b.a.sink] -= 1
        lab.funds(B, 1)
    book = SOURCE["clear"](lab, SMALL, reverse)
    after = SOURCE["survey"](lab, SMALL)
    return {"steering": steering, "before": before, "paid": book, "after": after}


def next_faces(surveys):
    return [surveys[str(u)]["ticket"][1] for u in SMALL]


def panel(width, priority, reverse):
    base, ids = REST["opening"](width, priority, "normal", True)
    blank, _ = LAB["restored"](base, ids, "flight", "")
    caught, inbound = LAB["restored"](base, ids, "flight", "B")
    direct, direct_in = LAB["restored"](base, ids, "local", "B")
    assert not direct_in
    large = SOURCE["large"](blank, reverse, {"C": HELD})
    fresh = SOURCE["fork"](blank, 50)
    fresh.funds(B, 1)
    first = SOURCE["survey"](fresh, SMALL)
    calibration = SOURCE["fork"](fresh, 160)
    for u in SMALL:
        calibration.funds(u, 3)
    warm = SOURCE["clear"](calibration, SMALL, reverse)
    start = SOURCE["survey"](calibration, SMALL)
    polarities = {}
    for label, sign in (("+", 1), ("-", -1)):
        money = {
            u: 141 * max(0, sign * w)
            for u, w in zip((INNER, J, D, N), PROG, strict=True)
        }
        polarities[label] = SOURCE["run"](calibration, SMALL, money, reverse)
    power = dict(warm=warm, initial=start, trials=polarities)
    faces = next_faces(first)
    double = faces.copy()
    result = []
    for i in range(47):
        # Fresh preparations reproduce the same measured inbound D→I→B receipt on
        # each trial. The only apparatus setting transferred is the five bought doors.
        if i:
            caught, pages = LAB["restored"](base, ids, "flight", "B")
            assert pages == inbound
        single = prepare(caught, "caught", faces, reverse)
        empty = prepare(caught, "withdrawn", faces, reverse)
        refill = prepare(direct, "fresh", faces, reverse)
        doubled = prepare(caught, "double", double, reverse)
        data = dict(caught=single, withdrawn=empty, fresh=refill, double=doubled)
        if not i:
            data["restored"] = prepare(caught, "restored", faces, reverse)
        result.append(data)
        faces = next_faces(single["after"])
        double = next_faces(doubled["after"])
    return dict(capture=inbound, field=large, power=power, first=first, trials=result)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the first archive.")
    rows = {}
    for p in (0, 1):
        for s in (0, 1):
            for width in (3, 5):
                rows[f"{width}/{p}/{s}"] = panel(width, p, s)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "neighbours.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced the exterior drive and all 47 paid capture settings on eight cuts."
    )


if __name__ == "__main__":
    main()
