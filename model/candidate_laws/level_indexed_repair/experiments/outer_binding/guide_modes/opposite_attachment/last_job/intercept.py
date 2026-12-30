"""Hold the first post-release receipt at 628, quote the jobs, and resume the same bank."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
TAP = 628
END = 547


def capture():
    baseline = json.loads(gzip.decompress((HERE / "level202.json.gz").read_bytes()))
    results = {}
    for n in (354, 355):
        bank, _, buyer = LAB["prepared"](202, n)
        start = bank.credit + bank.debit
        initial = int(bank.credit[TAP])
        while not bank.settled and bank.credit[TAP] == initial:
            bank.advance(limit=1)
        pending = np.flatnonzero(bank.stock[: bank.a.sink] > 1).tolist()
        assert pending == ([TAP] if n == 354 else [])
        cut = LAB["PAY"]["words"](bank, start)
        prices = {str(u): LAB["buy"](bank, u, 1) for u in (buyer, TAP, END)}
        pause = bank.credit + bank.debit
        bank.advance()
        assert LAB["PAY"]["words"](bank, start) == baseline["cases"][str(n)]["release"]
        results[str(n)] = dict(
            before_reopening=cut,
            after_reopening=LAB["PAY"]["words"](bank, pause),
            prices=prices,
        )
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; use --record for a new archive.")
    path = HERE / "intercept.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced closed, priced and reopened paths at 628.")
