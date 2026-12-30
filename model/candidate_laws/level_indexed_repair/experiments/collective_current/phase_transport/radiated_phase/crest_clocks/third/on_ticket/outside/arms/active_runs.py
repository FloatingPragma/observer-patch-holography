"""Settle both reply campaigns with the same pilot and independent service orders."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RULER = run_path(str(HERE / "flight.py"))["FIRST"] / "ruler"
RIG = run_path(str(RULER / "repeat.py"))
CAMPAIGNS = {
    "mixed": (402, 403, 411, 430, 432, 519, 520, 521, 643, 696),
    "dense": tuple(range(400, 698)),
}


def sample(marks, width, reverse, *, extra_drives=None):
    # The same two complete book cuts as work_clock/acquire.py. No clock
    # inference uses the service cuts or number of visits to a station.
    cuts = {}
    door = RIG["chart"](62737).index(62742)
    pilot = RIG["chart"](1945).index(1950)

    def cut(bank, loc, *_):
        n = int(bank.sent[loc[62737], door])
        if n in (200, 350) and n not in cuts:
            assert bank.sent[loc[1945], pilot] == 2*n - 1
            cuts[n] = {u: int(bank.credit[i] + bank.debit[i]) for u, i in loc.items()}

    result = RIG["trial"](640, width, reverse, reply_mark=marks, checkpoint=cut,
                          extra_drives=extra_drives)
    return {
        str(u): result[str(u)][2*cuts[200][u]:2*n]
        for u, n in cuts[350].items() if n > cuts[200][u]
    }


def acquire(record):
    rows = {}
    for key, marks in CAMPAIGNS.items():
        rows[key] = sample(marks, 2, False)
        assert rows[key] == sample(marks, 3, True)
        print(key, len(rows[key]), sum(len(w)//2 for w in rows[key].values()), flush=True)
    file = HERE / "active.json.gz"
    if record:
        raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert json.loads(gzip.decompress(file.read_bytes())) == rows
    print(sha256(file.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for initial capture.")
    acquire(bool(sys.argv[1:]))
