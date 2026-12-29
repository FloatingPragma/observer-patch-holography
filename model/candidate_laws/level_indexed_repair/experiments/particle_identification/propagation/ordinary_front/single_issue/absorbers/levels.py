"""Verify two complete-sphere experiments and translate local slots into physical tickets."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
REF = run_path(str(HERE.parents[3] / "levels.py"))
door = REF["door"]
ROUTES = BASE["ROUTES"]
LINKS = [
    (158, 155),
    *(link for route in ROUTES for link in zip(route, route[1:])),
    *zip(BASE["TARGET"], BASE["WATCH"]),
    *zip(BASE["PILOT"], BASE["WATCH"]),
]


def peers(level, u):
    return [door(level, u, k)[0] for k in range(3)]


def entry(roster, u, w):
    k = w & 7
    assert k < 6
    outgoing = k < 3
    return (
        outgoing,
        roster[str(u)][0 if outgoing else 1][k if outgoing else k - 3],
        w >> 3,
    )


def decode(row, roster):
    def result(u, w):
        return entry(roster, u, w)

    def ticket(t):
        if t is None:
            return None
        p, q, a, b, di, ci = t
        assert result(int(p), a) == (True, int(q), a >> 3)
        assert result(int(q), b) == (False, int(p), a >> 3)
        return p, q, di, ci, a >> 3

    science = {
        u: [
            (t, [result(int(u), w) for w in bytes.fromhex(words)])
            for t, words in events
        ]
        for u, events in row["science"].items()
    }
    jobs = {}
    for bid, case in row["jobs"].items():
        jobs[bid] = (
            [ticket(t) for t in case["tickets"]],
            [ticket(t) for t in case["close"]],
            {
                u: [result(int(u), w) for w in bytes.fromhex(words)]
                for u, words in case["books"].items()
            },
        )
    return science, jobs


def four():
    from dataclasses import replace
    import numpy as np

    law = run_path(str(HERE / "capture.py"))["BASE"]
    op = law["prepare"](4)
    assert op.names == list(range(5120))
    path = [158, 155, 138, 143, 136, 1553]
    hand = op.hand.copy()
    for u, v in zip(path, path[1:]):
        hand[u] = peers(5, u).index(v)
    wrong = int(op.near[136, hand[136]])
    assert wrong == 2577
    stock = op.active.astype(np.int32)
    stock[wrong] = stock[1553] = 0
    stock[158] += 1
    masks = op.mask.copy()
    masks[op.sources[0]] = 0
    masks[158] = 1
    bank = law["Settlement"](replace(op, hand=hand, stock=stock, mask=masks)).advance()
    nodes = np.flatnonzero(bank.credit + bank.debit)
    assert (
        bank.settled
        and not bank.stock[-1]
        and int(bank.debit.sum()) == int(bank.credit.sum()) == 5
    )
    return {str(i): bank.words(i).tobytes().hex() for i in nodes}


def verify():
    baseline = BASE["load"](HERE / "books.json.gz")
    archive = BASE["load"](HERE / "level5.json.gz")
    assert (
        len(LINKS) == len(set(LINKS)) == 27
        and archive["rows"].keys() == baseline["rows"].keys()
    )
    assert all(
        tuple(baseline["roster"][str(u)][0]) == tuple(peers(202, u))
        for u in map(int, baseline["roster"])
    )
    for u, (doors, slots) in archive["roster"].items():
        assert doors == peers(5, int(u)) and slots == sorted(doors)
        assert all(not REF["drains"](5, v) for v in [int(u), *doors])
    for level, bad in (
        (3, [(196, 387), (136, 1553), (192, 385)]),
        (4, [(136, 1553)]),
        (5, []),
    ):
        assert [(u, v) for u, v in LINKS if v not in peers(level, u)] == bad
    wave = BASE["FRONT"]["physical_ball"]
    assert all(
        wave(lambda u: peers(5, u), a, d)[b] == d
        for a, b, d in ((158, 390, 12), (158, 1640, 12), (390, 1640, 22))
    )
    for key, ar in archive["rows"].items():
        assert decode(ar, archive["roster"]) == decode(
            baseline["rows"][key], baseline["roster"]
        )
    # The marked incoming words themselves change at both targets.
    assert [
        a["rows"]["138/1/1/1"]["science"][u]
        for a in (baseline, archive)
        for u in ("390", "1640")
    ] == [[[12, "0d"]], [[12, "0b"]], [[12, "0c"]], [[12, "0d"]]]
    control = json.loads((HERE / "control4.json").read_text())
    route = [158, 155, 138, 143, 136, 2577]
    want = {str(u): bytearray() for u in route}
    for u, v in zip(route, route[1:]):
        want[str(u)].append(8 + peers(4, u).index(v))
        want[str(v)].append(11 + sorted(peers(4, v)).index(u))
    assert control == {u: w.hex() for u, w in want.items()}
    print(
        "Complete Level 5 matches every physical issue, receipt, payload, service cut, bid and witness date in all 12 trials. Complete Level 4 sends the same selected side at 136 to 2577 instead of 1553."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native reacquires; --record writes missing records."
        )
    if sys.argv[1:]:
        take = run_path(str(HERE / "capture.py"))["take"]
        raw = json.dumps(take(5), sort_keys=True, separators=(",", ":")).encode()
        p = HERE / "level5.json.gz"
        if sys.argv[1:] == ["--record"] and not p.exists():
            with p.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(p.read_bytes())
        control = four()
        p = HERE / "control4.json"
        if sys.argv[1:] == ["--record"] and not p.exists():
            with p.open("x") as f:
                json.dump(control, f, sort_keys=True)
                f.write("\n")
        assert control == json.loads(p.read_text())
    verify()
