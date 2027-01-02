"""Extend both orders of the 1486 sponsor runs through clearance and paired grants."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MENU = run_path(str(HERE.parents[3] / "openRSI/clock/returns/menu.py"))
PANEL = MENU["PANEL"]
T = PANEL["T"]
FILE = HERE / "drives.json.gz"
# Difference of total admissions at 10 between the two arms.
DOSES = (0, 103, 104, -104)


def instrument(key, bank, idx, reverse):
    from continuation import reserve, advance_reserved

    _, _, a, c, _, _ = key
    extra, opposite = (10, 3) if a == c else (3, 10)
    order = [int(idx[u]) for u in T["U"]]

    def lengths(state):
        return [int(state.credit[i] + state.debit[i]) for i in order]

    def strip(before, state):
        assert state.settled and not state.remaining
        return [
            state.words(i)[n:].tobytes().hex()
            for i, n in zip(order, before, strict=True)
        ]

    cut = lengths(bank)
    bank.advance(reverse=reverse)
    trials = [strip(cut, bank)]
    end = lengths(bank)
    extended = {}
    for dose in DOSES:
        grant = {int(idx[extra if dose > 1 else opposite]): abs(dose - 1)}
        follow = reserve(bank, grant)
        advance_reserved(follow, grant, reverse=reverse)
        trials.append(strip(end, follow))
        extended[dose] = follow
    for dose in (103, 104):
        start = extended[dose]
        here = lengths(start)
        for sponsor in (40, 19):
            grant = {int(idx[sponsor]): 26}
            repeat = reserve(start, grant)
            advance_reserved(repeat, grant, reverse=reverse)
            trials.append(strip(here, repeat))
    return trials


def capture():
    heard = {}

    def after(key, bank, idx, reverse):
        record = instrument(key, bank, idx, reverse)
        if reverse:
            assert heard[key] == record
        else:
            heard[key] = record

    rows = PANEL["records"]()
    replay = T["acquire"](
        jobs=PANEL["cases"](),
        orders=PANEL["orders"],
        stop_at=PANEL["stop"],
        after=after,
    )
    for j, (old, new) in enumerate(zip(rows, replay, strict=True), 1):
        assert new == old
        if not j % 48:
            print(j, "original records and both continuations agree", flush=True)
    return [heard[tuple(row[:6])] for row in rows]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if not FILE.exists():
        with FILE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
