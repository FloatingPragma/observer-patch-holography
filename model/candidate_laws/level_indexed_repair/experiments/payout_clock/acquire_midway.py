"""Run the three-door comparison from ordinary Level 4 openings."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
books_at_cut = run_path(str(HERE / "acquire_fork.py"))["books_at_cut"]
KNOBS = [4478, 4475, 4458, 4460, 4395, 4410, 4415, 4412, 4406, 1356, 1359, 1352, 4361, 1303, 1300]


def capture():
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement
    from opening import prepare

    results = []
    for rev in (False, True):
        base = prepare(4, 0, stock=1, seed=1477, reverse_priority=rev)
        panels = []
        for units, mute in ((3, False), (4, False), (4, True)):
            a = prepare(4, 7110, stock=1, seed=1477, reverse_priority=rev, mute_fifth=mute)
            assert a.sources == [2006, 3696, 9030, 5518, 4458] and a.bea == 7
            for field in ("near", "hand", "priority", "active"):
                assert (getattr(a, field) == getattr(base, field)).all()
            stock = a.stock.copy()
            stock[4468] = units
            cases = []
            for key in product(range(-1, 2), range(-1, 2), range(-2, 3), range(-1, 2)):
                i, j, k, t = key
                hand = a.hand.copy()
                hand[KNOBS] = [1, 2, 1, 0, 0, 1, 1, 2, 2, 1, 2, 2, 2, 1, 2]
                hand[4378] = 1-i
                hand[4450] = (1, 0, 2)[j+1]
                hand[[4435, 4524, 4425]] = [(0,1,1), (0,1,0), (0,1,2), (2,0,2), (2,2,0)][k+2]
                hand[[4403, 4401]] = [(1,2), (2,2), (2,1)][t+1]
                for reverse in (False, True):
                    bank = Settlement(replace(a, hand=hand, stock=stock))
                    while (bank.credit[4452] < 3 or
                           bank.debit[4468] + bank.credit[4468] < units+1):
                        assert not bank.settled
                        bank.advance(limit=1, reverse=reverse)
                    books = books_at_cut(bank, [0, a.bea, *a.sources[:-1]], rev, marked=True)
                    bank.advance(reverse=reverse)
                    assert bank.settled
                    if reverse:
                        assert cases[-1] == (key, books)
                    else:
                        cases.append((key, books))
            print(rev, units, mute, len(cases), flush=True)
            panels.append(cases)
        results.append(panels)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    data = json.dumps(capture(), separators=(",", ":")).encode()
    file = HERE / "midway.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert data == decompress(file.read_bytes())
    print(len(data), sha256(data).hexdigest())
