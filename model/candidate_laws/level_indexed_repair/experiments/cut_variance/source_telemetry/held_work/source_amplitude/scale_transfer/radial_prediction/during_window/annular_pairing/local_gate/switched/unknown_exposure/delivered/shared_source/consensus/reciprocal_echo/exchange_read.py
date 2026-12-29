"""Independently decode each observer's postflight record and every relay ticket."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "read.py"))
books = lab["books"]


def verify():
    key = "1500/0/annulus"
    science = json.loads(gzip.decompress((HERE / "crossed.json.gz").read_bytes()))[
        "annulus/0"
    ]["91"]
    messages = json.loads(gzip.decompress((HERE / "exchange.json.gz").read_bytes()))
    _, sites, _, _, _, opened, old = next(
        row for row in lab["source"]["cases"]() if row[0] == key
    )
    report = books["load"](HERE.parents[2] / "reports.json.gz")[key]["before"]["words"]
    marked = books["after_source"](opened, books["book"](old["early"]))
    base = books["after_source"](marked, books["book"](report))
    for mode in ("held", "late"):
        state = base
        local = {h: {} for h in (43, 91)}
        for rev, raw in enumerate(science[mode]):
            path, tip, helper = lab["route"](sites, 91, bool(rev))
            obs = lab["record"](state, raw, path, tip, helper, mode, wait=8)
            s, a, b, f = obs["credits"]
            local[path[0]]["echo"] = f - s
            local[tip]["wait"] = b - a
            state = books["after_source"](state, books["book"](raw))
        ends = []
        for muted in (False, True):
            later = state
            dec = {}
            frames = iter(messages[f"{mode}/{int(muted)}"])
            for x, y in ((43, 91), (91, 43)):
                path = lab["route"](sites, 91, x == 91)[0]
                path = path[: path.index(y) + 1]
                for name, maximum in (("echo", 3), ("wait", 10)):
                    counts = []
                    for raw in next(frames):
                        words = books["book"](raw)
                        traffic, paired = books["payments"](later, words)
                        assert len(paired) == sum(traffic.values())
                        counts.append(traffic)
                        later = books["after_source"](later, words)
                    first, last = counts
                    assert all(
                        first[h, v] + last[h, v] == maximum
                        for h in path[:-1]
                        for v in sites[h]["near"]
                    )
                    code = first[path[-2], y]
                    if muted:
                        assert code == 0
                    else:
                        reading = code - int(name == "wait")
                        assert reading == local[x][name]
                        dec[x, name] = reading
            assert next(frames, None) is None
            ends.append(later)
            if not muted:
                assert dec == {
                    (43, "echo"): 2,
                    (91, "echo"): 1,
                    (43, "wait"): 8 if mode == "held" else 0,
                    (91, "wait"): 8 if mode == "held" else 0,
                }
                print(mode, dec)
        assert ends[0] == ends[1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
