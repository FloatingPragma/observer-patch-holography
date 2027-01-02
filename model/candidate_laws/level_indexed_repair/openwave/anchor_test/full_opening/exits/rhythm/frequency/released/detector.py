"""Separate the two pulse classes and compare with independent bids at 13 and 16."""

from gzip import decompress
from hashlib import sha256
from itertools import accumulate, product
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
F, X = R["F"], R["X"]
LEFT = "++12+++"
RIGHT = "+20+++1"
PAIR = (3, 5, 4)
EVEN = (4, 4, 4)


def classify(pages, reports, w=0):
    marks, arrivals = R["read_window"](pages, reports, w)
    signs = "".join(
        "+" if x >= 251 else str(x - 248) for x in bytes.fromhex(pages["11"])
    )
    sent = [(j, {LEFT: "L", RIGHT: "R"}[signs[i - 7 : i]]) for i, j in marks]
    got = [
        (j, "R" if reports[j - 1][1] - reports[j - 2][1] == 5 else "L")
        for _, j in arrivals
    ]
    assert sent == got
    return "".join(tag for _, tag in sent)


def gap13(slots, pages):
    incoming = 251 + slots[13].index(22)
    word = bytes.fromhex(pages["13"])
    clock = list(accumulate(x < 251 for x in word))
    dates = [clock[i] for i, x in enumerate(word) if x == incoming][30:43]
    assert len(dates) == 13
    gaps = tuple(y - x for x, y in zip(dates, dates[1:]))
    assert gaps[:3] * 4 == gaps
    return min(gaps[i : i + 3] for i in range(3))


def primary(slots, panel):
    count = 0
    for (p, a, b, early), (_, _, pages, reports, _) in panel:
        expected = {(34,): "L", (34, 37): "LR", (37, 34): "LR", (): ""}.get(
            tuple(p), "R"
        )
        assert gap13(slots, pages) == (
            PAIR if expected == "LR" else EVEN if p else (3, 3, 6)
        )
        if early and p == [37, 34]:
            expected = "R"
        for w in range(12 if a == 456 else 1):
            classes = classify(pages, reports, w)
            assert classes == 4 * expected
            count += len(classes)
    return count


def job(doors, side, slots, bids=()):
    h, t = R["prepare"](doors, side, bids)
    probe = X["replay"](h, slots, [26], t)[2]
    return tuple(
        sum(x >= 251 for x in bytes.fromhex(probe.get(str(u), ""))) for u in (13, 16)
    )


def trial(slots, h0, first, p):
    h, t = R["prepare"](h0, first, p)
    g, lane, _ = X["replay"](h, slots, R["PRIMER"], t)
    end, side, pages = X["replay"](g, slots, [0] * 236 + [1] * 223, lane)
    assert h == end
    src = bytes.fromhex(pages["11"])
    dst = bytes.fromhex(pages["18"])
    issues = list(accumulate(x < 251 for x in dst))
    credits = list(accumulate(x >= 251 for x in src))
    reports = list(
        zip(
            [issues[i] for i, x in enumerate(dst) if x == 251 + slots[18].index(11)],
            [credits[i] for i, x in enumerate(src) if x == 249],
            strict=True,
        )
    )
    assert R["project"](g, lane) == R["read_window"](pages, reports)
    return pages, reports, h, side


def challenge(slots, h0, first):
    books = {}
    for p in ((13, 34), (34, 13), (29, 30), (30, 29), (34, 37), (37, 34)):
        pages, r, h, t = trial(slots, h0, first, p)
        assert classify(pages, r) == "LR" * 4
        assert R["rate"](*R["read_window"](pages, r)) == 2
        if 13 in p:
            assert F["price"](h) is None
            assert job(h, t, slots) == (1, 3)
            assert min(job(h, t, slots, (2, 7, 19))) >= 3
            assert gap13(slots, pages) == EVEN
        else:
            assert F["price"](h) == 2
            assert min(job(h, t, slots)) >= 3 and gap13(slots, pages) == PAIR
        books[p] = bytes.fromhex(pages["11"]), bytes.fromhex(pages["18"]), r
    for p in ((13, 34), (29, 30), (34, 37)):
        assert books[p] == books[p[::-1]]
    for a, b, (start, stop) in zip(
        books[13, 34],
        books[29, 30],
        [(94, 1069), (72, 873 - int(slots[18].index(11) == 2)), (17, 178)],
        strict=True,
    ):
        assert a[start - 1 : stop] == b[start - 1 : stop]
        assert a[start - 2] != b[start - 2] and a[stop] != b[stop]
    pages, _, h, t = trial(slots, h0, first, (10,))
    assert gap13(slots, pages) == PAIR and job(h, t, slots) == (0, 0)
    pages, r, h, t = trial(slots, h0, first, (8, 14))
    assert gap13(slots, pages) == (2, 5, 5) and min(job(h, t, slots)) >= 3
    assert R["rate"](*R["read_window"](pages, r)) == 0


def survey(slots, h0, first):
    workers = range(38)
    doubles = []
    for p in [()] + [(u,) for u in workers] + list(product(workers, repeat=2)):
        h, t = R["prepare"](h0, first, p)
        g, lane, _ = X["replay"](h, slots, R["PRIMER"], t)
        if R["rate"](*R["project"](g, lane)) == 2:
            doubles.append(p)
    assert doubles == [(13, 34), (29, 30), (30, 29), (34, 13), (34, 37), (37, 34)]
    print("Double rates among 1,483 starts", doubles)


def native(slots, h0, first, flip):
    acquisition = run_path(str(HERE / "acquire.py"))
    lab = acquisition["LAB"]
    base = lab["Settlement"](
        lab["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
    ).advance()
    for p in ((13, 34), (34, 13), (29, 30), (30, 29), (8, 14), (10,)):
        pages, r, h, t = trial(slots, h0, first, p)
        for reverse in (False, True):
            _, _, signed, reports, probe = acquisition["trial"](
                base, flip, p, 240, 240, False, reverse
            )
            assert signed == pages and reports == list(map(list, r))
            assert probe == X["replay"](h, slots, [26], t)[2]
    print("Additional native discharges agree on both traversals.")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Optional --native repeats the extra trials with the simulator."
        )
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["RAW"]
    for flip, cold, panel in json.loads(raw):
        setup = X["initial"](1744, flip, cold)
        n = primary(setup[0], panel)
        print("Reverse priority", flip, "classified pulses", n, flush=True)
        challenge(*setup)
        if sys.argv[1:]:
            native(*setup, flip)
        if not flip:
            survey(*setup)
    print("Both priorities. Matching pulse records, probe costs three and zero.")
