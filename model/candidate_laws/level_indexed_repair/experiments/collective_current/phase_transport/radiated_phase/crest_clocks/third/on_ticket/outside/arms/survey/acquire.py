"""Run the independent clocks on the same active level-indexed repair circuit."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "active_runs.py"))
RIG = LAB["RIG"]
G = RIG["lab"]["GUIDE"]
DRIVERS = (62751, 62795, 62797, 62834, 63116, 63152, 63205)
TURNS = 700


def alone(width, reverse):
    _, _, base, loc = RIG["opening"](width)
    grant = {loc[h]: 1 + 3*TURNS - int(base.stock[loc[h]]) for h in DRIVERS}
    # Leave an uncalled reserve at each clock. Collections are an external
    # instrument, so this is a reserved device run, not an uncollected queue.
    bank = G["reserve"](base, Counter(grant) + Counter(grant.keys()))
    opening = int(base.stock.sum())
    G["advance"](bank, grant, limit=0)
    while not bank.settled:
        old = bank.debit.copy()
        G["advance"](bank, limit=1, reverse=reverse)
        for u in np.flatnonzero(bank.debit != old):
            assert u in grant and bank.debit[u]-old[u] == 3
            for v in bank.a.near[u]:
                assert v != bank.a.sink and bank.stock[v] > 0
                bank.stock[v] -= 1
                bank.stock[bank.a.sink] += 1
    assert all(bank.debit[u]-base.debit[u] == 3*TURNS for u in grant)
    assert int(bank.stock.sum()) == opening+sum(grant.values())
    assert np.all(bank.stock[:-1] <= 1) and np.all(bank.stock >= 0)
    return RIG["lab"]["TURN"]["increments"](G["pages"](base, loc), G["pages"](bank, loc))


def acquire(record):
    drives = dict.fromkeys(DRIVERS, TURNS)
    rows = {"alone": alone(2, False)}
    assert rows["alone"] == alone(3, True)
    for name in ("dense", "mixed"):
        marks = LAB["CAMPAIGNS"][name]
        rows[name] = LAB["sample"](marks, 2, False, extra_drives=drives)
        assert rows[name] == LAB["sample"](marks, 3, True, extra_drives=drives)
        print(name, len(rows[name]), "matching books", flush=True)
    file = HERE / "books.json.gz"
    if record:
        data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        with file.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert json.loads(gzip.decompress(file.read_bytes())) == rows
    print(sha256(file.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first capture.")
    acquire(bool(sys.argv[1:]))
