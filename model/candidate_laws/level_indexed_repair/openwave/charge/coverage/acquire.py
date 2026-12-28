"""Reacquire the named preparation words and the independently marked readout."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
FAMILY = runpy.run_path(str(HERE / "explore.py"))
LAB = runpy.run_path(str(FAMILY["SOURCE"] / "acquire.py"))


def collect():
    forecast = json.loads((HERE / "readings.json").read_text())
    cold = LAB["native_open"](5007, False)
    calibration = LAB["read"]("calibration.json.gz")
    row = next(
        r for r in calibration["openings"] if (r["seed"], r["reverse"]) == (5007, False)
    )
    assert [cold.words(i).tobytes().hex() for i in range(38)] == row["books"]
    arms = {}
    for name, (prep, probe) in forecast["challenges"].items():
        # Each receiver has its own opening and closing admissions. A disposable
        # copy for each prefix permits reading that interval on its own clock.
        for k, hub in enumerate(probe):
            prefix = prep + probe[:k]
            schedule = [*prefix, hub, hub]
            bank = LAB["reserve"](cold, Counter(schedule))
            for u in prefix:
                LAB["advance_reserved"](bank, [u])
                assert bank.settled
            begin = bank.credit + bank.debit
            start_credit = int(bank.credit[hub])
            LAB["advance_reserved"](bank, [hub])
            assert bank.settled
            end = bank.credit + bank.debit
            end_credit = int(bank.credit[hub])
            LAB["advance_reserved"](bank, [hub])
            assert bank.settled and not bank.remaining
            intervals = [int(begin[hub]), int(end[hub])]
            assert all(bank.funding_log[hub, cut] == (1,) for cut in intervals)
            arms[f"{name}/{k}"] = {
                "prepTickets": [
                    bank.words(u)[len(bytes.fromhex(row["books"][u])) : begin[u]]
                    .tobytes()
                    .hex()
                    for u in range(38)
                ],
                "tickets": [
                    bank.words(u)[begin[u] : end[u]].tobytes().hex() for u in range(38)
                ],
                "closingTickets": [
                    bank.words(u)[end[u] :].tobytes().hex() for u in range(38)
                ],
                "ownAdmissionEntries": intervals,
                "ownCredits": [start_credit, end_credit],
            }
    return arms


if __name__ == "__main__":
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"]:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced independently marked native probe intervals.")
