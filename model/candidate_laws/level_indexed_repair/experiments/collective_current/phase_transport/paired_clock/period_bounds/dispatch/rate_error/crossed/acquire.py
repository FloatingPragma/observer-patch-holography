"""Release the same forty grants at different intakes on two Level 202 collars."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent / "two_returns.py"))
APP = run_path(str(TEST["LAB"] / "acquire.py"))
F, C = APP["F"], APP["C"]
PLANS = {"split": {2: 20, 102: 20}, "late": {35: 40}, "early": {2: 40}}


def release(a, ids, sites, plan, reverse, chart):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    start = replace(a, stock=stock, hand=np.zeros_like(a.hand),
                    mask=np.zeros_like(a.mask), sources=[])
    b = C["reserve"](F["Settlement"](start), {ids[f]: 40})
    hmark = 3 + list(a.priority[ids[p]]).index(ids[h])
    last = 0
    for t, amount in plan.items():
        b.advance(limit=2*(t-last), reverse=reverse)
        assert b.words(ids[p]).tolist().count(hmark) == t
        C["advance_reserved"](b, {ids[f]: amount}, limit=0)
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for var, target in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(var, target)
    words, marks, loss = F["capture"](b, chart)
    return {"words": words, "loss": loss}, marks


def capture(home=False):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in APP["SITES"]:
        lab = {"sites": sites, "chart": {}, "runs": {}}
        registrations = ([("xh", (sites[4], sites[1])), ("yh", (sites[6], sites[1]))]
                         if home else [("xf", (sites[4], sites[5])), ("ys", (sites[6], sites[3]))])
        for label, readers in registrations:
            lab[label] = {}
            a, lookup = F["REG"]["register"](base, ids, readers=readers)
            for tag, plan in PLANS.items():
                for reverse in (False, True):
                    chart = {}
                    run, marks = release(a, lookup, sites, plan, reverse, chart)
                    assert lab[label].setdefault(tag, marks) == marks
                    for key, value in chart.items():
                        assert lab["chart"].setdefault(key, value) == value
                    assert lab["runs"].setdefault(tag, run) == run
            print(sites[0], readers, flush=True)
        data.append(lab)
    if home:
        old = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
        for u, v in zip(old, data, strict=True):
            assert u["sites"] == list(v["sites"])
            assert u["chart"] == v["chart"] and u["runs"] == v["runs"]
        data = [{k: lab[k] for k in ("xh", "yh")} for lab in data]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for home, name in [(False, "books"), (True, "home")]:
        raw = capture(home)
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
