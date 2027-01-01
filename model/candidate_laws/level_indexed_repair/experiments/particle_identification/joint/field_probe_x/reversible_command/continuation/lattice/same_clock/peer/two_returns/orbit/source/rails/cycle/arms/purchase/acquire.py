"""Run the two earlier pulses, then price the same job on separate copies."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
C = run_path(str(HERE.parent / "check.py"))
M = run_path(
    str(
        A["LAW"]
        / "experiments/particle_identification/energy/rest_pair/optical_x/mobile_meter/acquire.py"
    )
)


def price(bank, ids, end):
    workers = dict(enumerate(ids))
    cp = M["clone"](bank, workers, space=1100, roster=workers)
    cp.front = np.pad(cp.front, ((0, 0), (0, 1100)))
    lab = M["Lab"](cp, workers)

    def drain():
        before = cp.credit + cp.debit
        while any(cp.stock[u] > 1 for u in ids[6:]):
            for u in ids[6:]:
                if cp.stock[u] > 1:
                    lab.command([u])
        return lab.pages(before)

    clear = drain()
    if end:
        for i in (6, 8):
            lab.funds(i + int(end == "outer"), 4)
    test = drain()
    # Batch identical consecutive instructions. Supply one new unit only
    # when the next job would otherwise be unaffordable.
    h = ids[1]
    before = cp.credit + cp.debit
    affordable = int(cp.stock[h]) - 1
    fresh = 1026 - affordable
    assert 0 < fresh < 1026
    lab.command([h] * affordable + [-h - 1, 1, h] * fresh)
    assert cp.stock[h] == 1 and cp.hand[h] == bank.hand[h]
    return dict(clear=clear, test=test, fresh=fresh, jobs=lab.pages(before))


def trial(a, ids, row, reverse):
    opening = replace(a, stock=a.stock.copy())
    opening.stock[ids] = row["stock"]
    early = row["pulses"][:2]
    bank = A["reserve"](A["Settlement"](opening), Counter(ids[i] for i in early))
    for station in early:
        bank.advance(limit=128, reverse=reverse)
        A["advance_reserved"](bank, {ids[station]: 1}, limit=0)
    last = 128
    out = []
    for j in range(143, 151):
        bank.advance(limit=2 * (j - last), reverse=reverse)
        last = j
        assert bank.debit[ids[1]] == 3 * j
        for u, v in ((ids[0], ids[1]), (ids[1], ids[0])):
            assert bank.words(u).tolist().count(3 + list(a.priority[u]).index(v)) == j
        for i, u in enumerate(ids):
            assert row["words"][i].startswith(bank.words(u).tobytes().hex())
        out.append({mode: price(bank, ids, mode) for mode in ("", "outer", "near")})
    return out


def acquire(case):
    a, ids = A["setup"](case["level"], case["side"], False, False)
    assert ids == case["ids"]
    result = {}
    for name, row in case["rows"].items():
        if not row["pulses"]:
            continue
        for reverse in (False, True):
            out = trial(a, ids, row, reverse)
            assert result.setdefault(name, out) == out
    print(case["level"], case["side"], len(result), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = json.dumps(
        [acquire(case) for case in C["load"]("one_unit")],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "prices.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
