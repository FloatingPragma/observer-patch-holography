"""Buy two ordinary grants on the native engine at the specified observer's cut."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
ARMS = run_path(str(HERE / "forecast.py"))["ARMS"]
A = LAB["A"]


def acquire(opening, trigger, reverse, amount=1):
    if not isinstance(amount, int) or amount < 1:
        raise ValueError("The second purchase must admit a positive number of units.")
    funding = Counter([9])
    if trigger:
        funding[trigger[0]] += amount
    bank = A["reserve"](opening, funding)
    old_entries = bank.credit + bank.debit
    old_grants = {key: len(seq) for key, seq in bank.funding_log.items()}
    A["advance_reserved"](bank, [9], limit=0)
    if trigger:
        home, signature = trigger
        while True:
            local = bank.words(home)[old_entries[home]:].tolist()
            if local == signature:
                break
            assert local == signature[:len(local)] and not bank.settled
            bank.advance(limit=1, reverse=reverse)
        A["advance_reserved"](bank, {home: amount}, limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    grants = {}
    for (home, pos), seq in sorted(bank.funding_log.items()):
        amounts = seq[old_grants.get((home, pos), 0):]
        if amounts:
            grants.setdefault(str(home), []).append([pos - int(old_entries[home]), *amounts])
    return dict(books=LAB["PAY"]["words"](bank, old_entries), grants=grants)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new native books.")
    opening = LAB["opening"]()
    records = {}
    for arm, trigger in ARMS.items():
        books = acquire(opening, trigger, False)
        assert books == acquire(opening, trigger, True)
        records[arm] = books
    path = HERE / "books.json.gz"
    result = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(result, mtime=0))
    assert gzip.decompress(path.read_bytes()) == result
    print("Reproduced four native trials in both service enumerations.")


if __name__ == "__main__":
    main()
