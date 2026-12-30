"""What 3, 19 and 21 can measure without an input label or the book of 8."""

from collections import Counter
from hashlib import sha256
from itertools import groupby
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "balance.py"))
LAB = BASE["LAB"]
STATIONS = (3, 19, 21)


def report(site, relay):
    """Stop at the first return of a pilot bit from 8."""
    stamps = []
    issues = 0
    seen = False
    ready = False
    for sent, v, mark in LAB["sequence"](site):
        if relay and sent and v == 8:
            issues += 1
            if issues == 2:
                ready = bool(mark & 6)
        if not sent and v == 8:
            if mark & 6:
                seen = True
                break
            stamps.append(mark)
    if not seen:
        return None
    refund = 0
    if not relay and stamps and not stamps[0] & 1:
        # The opening payment from 8 can trigger a return on an empty arm.
        for sent, block in groupby(LAB["sequence"](site), key=lambda t: t[0]):
            if sent:
                size = sum(1 for _ in block)
                assert size in (1, 2)
                refund = 2 - size
                break
        else:
            raise ValueError("Missing branch response")
    return len(stamps), refund, ready


def combine(reports):
    if any(reports[h] is None for h in STATIONS) or not reports[3][2]:
        return None
    return sum(reports[h][0] - reports[h][1] for h in STATIONS)


def panel(books):
    return {h: report(books[str(h)], h == 3) for h in STATIONS}


def load():
    raw = lzma.decompress((HERE / "fan.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == "0f2ff095221b8cb12639c9db69ce33c799ce93b2ddb9f11aae7fa751dcdfb9d3"
    return json.loads(raw)


def audit(books, target):
    reports = panel(books)
    assert combine(reports) == target
    assert min(2, sum(r[0] > 0 for r in reports.values())) == min(2, target)
    return sum(r[0] for r in reports.values()) - target


def check():
    data = load()
    assert len(data) == 84
    counts, surplus = Counter(), Counter()
    for start in STATIONS:
        for stock, x, y in BASE["settings"]():
            books, digest = data[f"{start}/{stock}/{x}/{y}"]
            assert len(bytes.fromhex(digest)) == 32
            sites = LAB["match"](books)
            assert all(m < 8 for book in sites.values() for _, _, m in book)
            assert next(v for sent, v, _ in sites[8] if sent) == start
            target = stock + bool(x) + bool(y)
            extra = audit(books, target)
            assert extra == int(stock == 2 and ((start == 19 and not x) or (start == 21 and not y)))
            surplus[extra] += 1
            counts[target] += 1
        late, _ = data[f"{start}/late"]
        LAB["match"](late)
        reports = panel(late)
        assert not reports[3][2] and combine(reports) is None
        assert sum(r[0] for r in reports.values()) == 1
    assert counts == {0: 3, 1: 15, 2: 27, 3: 24, 4: 12}
    assert surplus == {0: 75, 1: 6}

    # These are the discovery cases. Both changed-door false positives disappear.
    for key, (books, _) in BASE["load"]().items():
        if key.endswith("/changed"):
            audit(books, 0)
        else:
            stock, x, y = map(int, key.split("/")[1:])
            audit(books, stock + bool(x) + bool(y))
    print("New totals", counts, "excess before correction", surplus)
    print("Three late controls refused. Original 56 reports agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
