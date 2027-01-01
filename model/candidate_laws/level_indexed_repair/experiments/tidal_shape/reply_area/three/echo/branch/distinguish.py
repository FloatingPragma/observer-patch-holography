"""Try each grant at a single station on copies of the matched short books."""

from gzip import decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "acquire.py"))
WATCH = B["WATCH"]


def small(banks, u, m, reverse):
    result = []
    for bank in banks:
        grant = {u: m}
        child = B["N"]["reserve"](bank, grant)
        B["N"]["advance_reserved"](child, grant, reverse=reverse)
        assert child.settled and not child.remaining
        words = []
        for v in WATCH:
            prefix = bank.words(v).tobytes()
            book = child.words(v).tobytes()
            assert book.startswith(prefix)
            words.append(book[len(prefix) :])
        result.append(words)
    return result


def check():
    records = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    for i, (payer, priority) in enumerate(product((19, 21), (False, True))):
        banks = []
        for j in (0, 1):
            _, ids, bank = B["opening"](payer, priority, 300, bool(j), False)
            assert [bank.words(u).tobytes().hex() for u in ids] == records[2 * i + j][
                "words"
            ]
            banks.append(bank)
        for u, m in product(WATCH, range(1, 5)):
            plain, added = small(banks, u, m, False)
            assert [plain, added] == small(banks, u, m, True)
            if m < 4:
                assert plain == added
            if (u, m) == (7, 4):

                def credits(row):
                    return tuple(sum(b >= 3 for b in w) for w in row[2:])

                assert credits(plain) == (3, 3) and credits(added) == (4, 5)
                print(payer, priority, credits(plain), credits(added))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
