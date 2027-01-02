"""Native full-sphere trials. Compare every paid word on all reader placements."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement
from opening import prepare

books_at_cut = run_path(str(HERE / "acquire_fork.py"))["books_at_cut"]
PAIRS = ((4366, 4363), (4450, 4455), (4450, 4405))


def mount(a, even, odd):
    """Same whole-home exchange as clock_crossing/common_source/returns/mount.py."""
    f = np.arange(a.sink + 1, dtype=np.int32)
    f[[0, 1, even, even+1]] = [even, even+1, 0, 1]
    names = a.names.copy()
    names[0], names[even//2] = names[even//2], names[0]
    p = a.priority[f]
    b = replace(a, names=names, near=f[a.near[f]], priority=np.where(p < 0, -1, f[p]),
                stock=a.stock[f], mask=a.mask[f], hand=a.hand[f], active=a.active[f],
                sources=f[a.sources].tolist(), bea=int(f[odd]))
    return b, f


def first_exit_control(bank, sizes):
    """Allow later traffic up to the first payment back, even on a skipped branch."""
    parents = {4363: 4452, 4366: 4363, 4455: 4452, 4450: 4455, 4405: 4450, 4444: 4447}
    for u, parent in parents.items():
        words = bank.words(u) & 7
        door, = np.flatnonzero(bank.a.near[u] == parent)
        first = np.flatnonzero(words == door)[0]
        assert int((words[:first] >= 3).sum()) == max(1, sizes[u])


def measure(a, rev, reverse):
    base = Settlement(a)
    while base.credit[4452] < 3 or base.credit[4468] + base.debit[4468] < 4:
        assert not base.settled
        base.advance(limit=1, reverse=reverse)
    rows = books_at_cut(base, [0, a.bea, *a.sources], rev)
    sizes = {u: int(base.credit[u]) for u in (4363, 4366, 4455, 4450, 4405, 4444)}
    base.advance(reverse=reverse)
    assert base.settled
    first_exit_control(base, sizes)
    active = np.flatnonzero(base.debit + base.credit)
    reports = []
    for even, odd in PAIRS:
        b, f = mount(a, even, odd)
        copy = Settlement(b).advance(reverse=reverse)
        assert copy.settled and np.array_equal(np.diff(copy.start)[f], np.diff(base.start))
        for u in active:
            assert a.address(u) == b.address(f[u])
            assert np.array_equal(base.words(u), copy.words(f[u]))
        reports.append([copy.front[i, :sizes[u]].tolist() for i, u in enumerate((even, odd))])
    return rows, reports


def collect():
    results = []
    for rev in (False, True):
        base = prepare(4, 0, stock=1, seed=1477, reverse_priority=rev)
        stock = base.stock.copy()
        stock[4468] = 3
        cases = []
        for x, y, e in product(range(7), range(7), range(3)):
            for extra in range(3 if y in (3, 6) else 1):
                hand = base.hand.copy()
                hand[[4478, 4378, 4361, 4475, 4458, 4460, 4395, 4410, 4406]] = [1,2,1,2,1,0,1,0,1]
                hand[[4363, 4366]] = [(2,0), (1,0), (1,2), (1,1), (0,0), (0,2), (0,1)][x]
                hand[[4455, 4450]] = [(1,1), (0,1), (0,0), (0,2), (2,1), (2,0), (2,2)][y]
                hand[[4444, 4435]] = [(1,0), (0,0), (2,0)][e]
                hand[4405] = [0, 2, 1][extra]
                a = replace(base, hand=hand, stock=stock)
                rows, reports = measure(a, rev, False)
                assert (rows, reports) == measure(a, rev, True)
                cases.append(([x, y, e, extra], rows, reports))
        print(rev, len(cases), flush=True)
        results.append(cases)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    data = json.dumps(collect(), separators=(",", ":")).encode()
    file = HERE / "gaps.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert data == decompress(file.read_bytes())
    print(len(data), sha256(data).hexdigest())
