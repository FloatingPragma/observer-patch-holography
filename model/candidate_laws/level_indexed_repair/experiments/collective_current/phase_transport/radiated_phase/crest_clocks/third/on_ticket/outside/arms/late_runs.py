"""Independently change the late messages after ordinary local receipts."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
FILE = HERE / "late.json.xz"
WRITERS = (
    ((62737, 1612), (62744, 1654), (62746, 1632), (62746, 1634), (62834, 1605)),
    ((62737, 1413), (62744, 1436), (62834, 1407), (62832, 1405), (63112, 1416)),
)


def collect(bank, ix, roster, reverse, wait):
    from continuation import reserve

    writers = WRITERS[int(reverse)]
    assert wait == "plain" and len(roster) == 17
    assert all(len(bank.words(ix[u])) < n for u, n in writers)
    assert not bank.mask.any()
    trials = []
    # The complete prefix before the first appointment is identical.
    while all(len(bank.words(ix[u])) < n for u, n in writers):
        assert not bank.settled
        bank.advance(limit=1, reverse=bool(reverse))

    for setting in range(32):
        trial = reserve(bank, {})
        pending = {1 << k: (ix[u], n) for k, (u, n) in enumerate(writers)}
        while pending:
            for bit, (i, n) in pending.copy().items():
                book = trial.words(i)
                assert len(book) <= n
                if len(book) == n:
                    assert int(book[-1]) % 8 >= 3 and not trial.mask[i] & bit
                    if setting & bit:
                        trial.mask[i] |= bit
                    del pending[bit]
            if pending:
                assert not trial.settled
                trial.advance(limit=1, reverse=bool(reverse))
        trial.advance(reverse=bool(reverse))
        assert trial.settled
        trials.append({u: trial.words(ix[u]).tobytes().hex() for u in roster})
    return trials


def check(record):
    rows = []
    for win in (0, 1):
        design = ("three", 2, 1, 52, win, "last", "three")
        shot = LAB["native_trial"](design, "plain", survey=collect, blind=True)
        assert not shot["authored"]
        rows.append([WRITERS[win], shot["chart"], shot["cuts"]])
        print("Window", win, len(shot["cuts"]), flush=True)
    raw = json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()
    if record:
        with FILE.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(FILE.read_bytes()) == raw
    print(FILE.stat().st_size, sha256(FILE.read_bytes()).hexdigest(), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    check("--record" in sys.argv)
