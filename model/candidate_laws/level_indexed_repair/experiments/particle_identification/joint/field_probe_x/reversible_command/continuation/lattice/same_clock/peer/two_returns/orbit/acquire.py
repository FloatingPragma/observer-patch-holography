"""Native settlement with commands after specified complete F receipt groups."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parent / "acquire.py"))
F = APP["F"]
C = APP["C"]


def trigger(page, to_p, to_d):
    """Use only F's outgoing blocks on its last four complete groups."""
    turns = [list(g) for issued, g in groupby(page, lambda n: n < 3) if issued]
    assert len(turns) == 21
    (a,) = [i for i, block in enumerate(turns[-4:]) if to_p not in block]
    (b,) = [i for i, block in enumerate(turns[-4:]) if to_d not in block]
    return b == a + 2


def release(a, ids, sites, q, z, order, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    stock[ids[f]] += q
    stock[ids[y]] += 3 * z
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    b = F["Settlement"](opening)
    mark = 3 + list(a.priority[ids[f]]).index(ids[p])
    offset = 0
    if order == "auto":
        offset = 21
        b.advance(limit=2 * offset, reverse=reverse)
        page = b.words(ids[f]).tolist()
        assert page.count(mark) == offset and page[-1] < 3
        doors = list(b.near[ids[f]])
        if trigger(page, doors.index(ids[p]), doors.index(ids[d])):
            b = C["reserve"](b, {ids[f]: 1})
            C["advance_reserved"](b, {ids[f]: 1}, limit=0)
        order = "FFYY"
    taps = [ids[f if letter.upper() == "F" else y] for letter in order]
    amount = 1 if order == "f" else 2
    if taps:
        b = C["reserve"](b, dict(Counter(taps * amount)))
    for j, target in enumerate(taps, 1):
        b.advance(limit=32, reverse=reverse)
        page = b.words(ids[f]).tolist()
        assert page.count(mark) == offset + 16 * j and page[-1] < 3
        C["advance_reserved"](b, {target: amount}, limit=0)
    b.advance(reverse=reverse)
    assert b.settled
    if taps:
        assert not b.remaining
        for var, target in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
            assert np.array_equal(var, target)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    return {"words": words, "loss": loss}, chart


def acquire(orders):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        lab = {"sites": sites, "chart": {}, "runs": {}}
        for z, q, order in product(range(2), range(8), orders):
            key = f"{z}{q}{order}"
            for reverse in (False, True):
                run, chart = release(a, lookup, sites, q, z, order, reverse)
                for k, value in chart.items():
                    assert lab["chart"].setdefault(k, value) == value
                assert lab["runs"].setdefault(key, run) == run
            print(sites[0], key, len(run["words"]), flush=True)
        data.append(lab)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for name, orders in [
        ("feedback", ("auto",)),
        ("odd", ("f",)),
        ("books", ("", "FYYF", "YFFY", "FFFF")),
    ]:
        raw = json.dumps(
            acquire(orders), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
