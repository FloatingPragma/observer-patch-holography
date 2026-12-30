"""Keep each pilot and change only the admission of the second release."""

from copy import deepcopy
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
WORK = run_path(str(HERE.parent / "acquire.py"))
ROUND = WORK["ROUND"]
W = WORK["W"]
F = WORK["F"]
words = WORK["words"]
basket = WORK["basket"]
TRIGGERS = ("early", "together", "late")
ARCHIVES = {"long": "books.json.gz", "outer": "pilot.json.gz"}


def scene(key):
    lane, length, _, clock, order = key.split("/")
    return F["shoot"](int(lane), int(length), "hit", clock, int(order), survey_cuts=True)


def charts(bank, pos, pages):
    back = {v: k for k, v in pos.items()}
    return {u: [[back.get(int(v)) for v in group[pos[u]]]
                for group in (bank.near, bank.priority)] for u in pages}


def run(key, old, when, reverse):
    opening, _, pos = scene(key)
    a, d = old["donors"]
    x, y = old["inner"][3], old["trap"]
    witness = old["path"][-2]
    stock = opening.a.stock.copy()
    stock[pos[a]] += 1
    bank = W.Settlement(replace(opening.a, stock=stock))
    while bank.debit[pos[a]] == 0:
        bank.advance(limit=1, reverse=reverse)
        assert not bank.settled
    assert bank.debit[pos[a]] == 1 and not bank.credit[pos[a]]
    bank = W.reserve(bank, [pos[a], pos[d]])
    release = [pos[a], pos[d]] if when == "early" else [pos[a]]
    W.advance_reserved(bank, release, limit=0)
    trigger = {"early": None, "together": witness, "late": y}[when]
    tests = {}
    while not bank.settled:
        previous = deepcopy(bank)
        bank.advance(limit=1, reverse=reverse)
        for u in (x, y):
            if previous.credit[pos[u]] == 0 and bank.credit[pos[u]]:
                assert bank.credit[pos[u]] == 1
                tests[u] = [basket(b, pos, u) for b in (previous, bank)]
        if trigger is not None and bank.credit[pos[trigger]] == 1:
            W.advance_reserved(bank, [pos[d]], limit=0)
            trigger = None
    assert not bank.remaining and trigger is None
    assert not bank.stock[bank.a.sink]
    assert bank.funding_log == {(pos[a], 1): (1,), (pos[d], 0): (1,)}
    pages = words(bank, pos)
    assert sum(map(len, pages.values())) == 2*int((bank.credit + bank.debit).sum())
    assert set(tests) == {x, y}
    controls = [basket(bank, pos, x, e) for e in range(3)]
    names = set(pages)
    for probe in [*tests[x], *tests[y], *controls]:
        names.update(probe[1])
    return dict(pages=pages, tests=tests, controls=controls,
                charts=charts(bank, pos, names), digest=bank.fingerprint()), bank


def audit(left, right):
    assert left.funding_log == right.funding_log
    assert left.progress[0] % 2 == right.progress[0] % 2
    for field in ("opening_stock", "stock", "hand", "sent", "credit", "debit", "mask",
                  "page", "near", "priority", "direct", "front", "known", "offer", "ack"):
        assert np.array_equal(getattr(left, field), getattr(right, field)), field


def acquire(clock):
    old = json.loads(gzip.decompress((ROUND / "books.json.gz").read_bytes()))
    for lane, length, priority in product(range(2), (2, 3), range(2)):
        key = f"{lane}/{length}/hit/{clock}/{priority}"
        rows = {}
        for trigger in TRIGGERS:
            row, bank = run(key, old[key], trigger, False)
            again, back = run(key, old[key], trigger, True)
            assert again == row
            audit(bank, back)
            if trigger == "early":
                initial = bank
            else:
                audit(initial, bank)
            rows[trigger] = row
        yield key, rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    for clock, name in ARCHIVES.items():
        raw = json.dumps(dict(acquire(clock)), sort_keys=True, separators=(",", ":")).encode()
        dst = HERE / name
        if sys.argv[1:] and not dst.exists():
            with dst.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dst.read_bytes()) == raw
        print(clock, sha256(raw).hexdigest(), len(raw), dst.stat().st_size)
