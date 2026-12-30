"""Replay extra local replies, check restoration, and export four signed books."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "repeat.py"))
CLOCK = run_path(str(HERE.parent / "clock_read.py"))
chart = CLOCK["G"]["R"]["P"]
STATIONS = (1950, 1945, 1947, 1949)
CUTS = {190, 610, 203, 222, 322}
F, R = 62737, 62742


def native(marks, width, reverse):
    cuts = {}
    levels = {}

    def snapshot(bank, loc, pending, accepted, reports, delay):
        c = int(bank.sent[loc[F], S["chart"](F).index(R)])
        if c not in CUTS or c in cuts:
            return
        if not marks and c in (190, 610):
            levels[c] = {u: int(bank.credit[i] + bank.debit[i]) for u, i in loc.items()}
        receipts = int(bank.sent[loc[1945], S["chart"](1945).index(1950)])
        unused = dict(bank.remaining)
        left = unused.pop(loc[1950], 0)
        n = sum(m < receipts for m in marks)
        assert receipts == 2 * c - 1 and all(receipts not in (m, m + 1) for m in marks)
        assert bank.debit[loc[1950]] == 1 + 3 * n
        assert delay is None and bank.mask.max() == 0
        cuts[c] = (
            bank.stock[:-1].tobytes(),
            bank.hand.tobytes(),
            int(bank.stock[-1]) - 3 * n,
            dict(pending),
            unused,
            left - 3 * (len(marks) - n),
            tuple(bank.progress),
            dict(accepted),
            dict(reports),
        )

    raw = S["trial"](640, width, reverse, reply_mark=marks, checkpoint=snapshot)
    assert set(cuts) == CUTS
    if not marks:
        period = CLOCK["G"]["load"](HERE / "period.json.gz")
        # For this 1603 arm the local preparation has an empty prior book.
        for u in levels[190]:
            word = bytes.fromhex(raw.get(str(u), ""))
            span = word[levels[190][u] : levels[610][u]]
            assert span == bytes.fromhex(period.get(str(u), "")) * 420
    return raw, cuts


def normalize(raw, marks):
    result = dict(raw)
    clicks = 0
    triggers = []
    for u in STATIONS:
        w = bytes.fromhex(raw[str(u)])
        pre = chart["inputs"](u, False)
        post = chart["peers"](u)
        clean = bytearray()
        sent = received = 0
        for x in w:
            assert x < 6
            if u == 1950:
                if x >= 3 and pre[x - 3] == 1945:
                    clicks += 1
                if x < 3:
                    sent += 1
                    if sent > 1:
                        if post[x] == 1945:
                            triggers.append(clicks)
                        continue
            elif x >= 3 and pre[x - 3] == 1950:
                received += 1
                if received > int(u == 1947):
                    continue
            clean.append(x)
        result[str(u)] = clean.hex()
    assert triggers == list(marks)
    return result


def acquire():
    baseline, state = native((), 2, False)
    controls = {}
    for marks in [(400,), (401,), (437,), (437, 637)]:
        row, cuts = native(marks, 2, False)
        assert cuts == state and normalize(row, marks) == baseline
        if marks[0] == 437:
            again, control = native(marks, 3, True)
            bare, base_larger = native((), 3, True)
            assert control == base_larger and normalize(again, marks) == bare
            assert row == again and bare == baseline
        controls["/".join(map(str, marks))] = {str(u): row[str(u)] for u in STATIONS}
        print(
            "restored counters, working holdings, hands and every other book",
            marks,
            flush=True,
        )
    return controls


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "marks.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
