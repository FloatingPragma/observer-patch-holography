"""Apply the relay clock after matched through-going releases on both collars."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
ECHO = run_path(str(HERE.parent / "echo_clocks/acquire.py"))
OUT = HERE / "echoes.json.gz"


def capture():
    rows = {}
    for priority in (0, 1):
        for mode, triggers in (
            ("divert", (None,)),
            ("through", (None, 2004, 1994)),
            ("hit", (None, 2011, 2037)),
        ):
            for rings in (7, 10):
                for name, site in zip(LAB["TRIGGERS"], triggers):
                    bank, pos, details = ECHO["release"](mode, priority, rings, site)
                    assert bank.settled and not bank.remaining
                    assert bank.funding_log == {
                        (pos[u], after): (details["funding"][u],)
                        for u, after in details["admissions"]
                    }
                    if name == "early":
                        initial = bank
                    else:
                        LAB["audit"](initial, bank)
                    trial = ECHO["interrogate"](bank, pos, details, catcher_bids=True)
                    key = f"{mode}/{priority}/{name}"
                    if rings == 7:
                        rows[key] = trial
                    else:
                        assert rows[key] == trial
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(OUT.read_bytes()) == raw
    print(sha256(raw).hexdigest(), len(raw), OUT.stat().st_size)
