"""Two unforced return trains. All test purchases take place on disposable forks."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "free_release" / "acquire.py"))
C = run_path(
    str(
        Path(F["Settlement"].__init__.__code__.co_filename).with_name("continuation.py")
    )
)
DEVICE = F["REG"]["RIG"]["LAB"]
SITES = [
    (662994, 662999, 663006, 662829, 662830, 663005, 662980),
    (1728332, 1728345, 1727676, 1728335, 1728330, 1727667, 1727670),
]


def purchase(b, ids, payers):
    roster = set(payers)
    for u in payers:
        roster.update(2 * int(b.a.names[i // 2]) + int(i % 2) for i in b.near[ids[u]])
    cp = DEVICE["clone"](b, ids, space=800, roster=sorted(roster))
    cp.front = np.pad(cp.front, ((0, 0), (0, 800)))
    app = DEVICE["Lab"](cp, ids)
    origin = cp.credit + cp.debit
    requests = []
    for u in payers:
        i = ids[u]
        fresh = []
        for _ in range(360):
            bit = int(cp.stock[i] == 1)
            fresh.append(str(bit))
            app.funds(u, bit)
            app.command([i])
        requests.append("".join(fresh))
        assert cp.stock[i] == 1 and cp.hand[i] == b.hand[i]
    return dict(requests=requests, jobs=app.pages(origin))


def trial(a, ids, sites, arm, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    b = F["Settlement"](opening)
    pulse = {} if arm == "free" else {ids[f if arm == "F" else y]: 2}
    if pulse:
        b = C["reserve"](b, pulse)
    hmark = 3 + list(a.priority[ids[p]]).index(ids[h])
    last = 0
    bills = {}
    for t in (16, *range(24, 33), 87, 88):
        # Work limit only locates the required complete intake in this opening.
        if pulse:
            C["advance_reserved"](
                b, pulse if last == 16 else {}, limit=2 * (t - last), reverse=reverse
            )
        else:
            b.advance(limit=2 * (t - last), reverse=reverse)
        assert b.words(ids[p]).tolist().count(hmark) == t
        if t > 16:
            bills[str(t)] = purchase(b, ids, (p, d))
        last = t
    b.advance(reverse=reverse)
    assert b.settled
    for var, target in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(var, target)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    fronts = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, bills=bills), fronts


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in SITES:
        result = dict(sites=sites, chart={}, runs={}, marks={})
        for tag, peer in zip(("X", "Y"), sites[4::2], strict=True):
            a, lookup = F["REG"]["register"](base, ids, readers=(peer, sites[1]))
            for arm in ("free", "F", "Y"):
                for reverse in (False, True):
                    chart, run, front = trial(a, lookup, sites, arm, reverse)
                    for k, v in chart.items():
                        assert result["chart"].setdefault(k, v) == v
                    assert result["runs"].setdefault(arm, run) == run
                    assert result["marks"].setdefault(tag + arm, front) == front
                print(sites[0], tag, arm, len(run["words"]), flush=True)
        data.append(result)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    data = acquire()
    extra = []
    for lab in data:
        earlier = {}
        for arm, run in lab["runs"].items():
            bids = run["bills"]
            earlier[arm] = {k: bids.pop(k) for k in list(bids) if k not in ("24", "88")}
        extra.append(earlier)
    original = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    assert decompress((HERE / "books.json.gz").read_bytes()) == original
    print(sha256(original).hexdigest())
    raw = json.dumps(extra, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bids.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
