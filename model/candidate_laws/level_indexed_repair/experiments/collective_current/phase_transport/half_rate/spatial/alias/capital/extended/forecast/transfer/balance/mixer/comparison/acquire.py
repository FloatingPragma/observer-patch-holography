"""Buy three local changes. Keep the original pulse books and every matched control."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
A, Q = M["A"], M["Q"]
FILE = HERE / "copies.json.gz"
PLAN = "b9658bc1c14b520db59840c5c8ca14f5d58ecf8b6a1b70bb5f2f3e0b8c03be14"
CONFIGS = ("XBC", "BC", "XC", "XB", "")


def sites(rings, chart):
    left, mid, right = rings
    (x,) = set(chart[left[-3]][0]) - set(left)
    b = right[-2]
    c = left[1]
    t, y = mid[4:6]
    (clock,) = set(chart[t][1]) - set(mid)
    (payer,) = set(chart[b][1]) - set(right)
    return x, b, c, t, y, clock, payer


def branch(K, parent, nodes, roles, chart, k, config, reverse):
    import numpy as np

    x, b, c, _, _, _, payer = roles
    i = 3 + chart[b][1].index(payer)

    def mount(bank):
        return A["mounting"](K, bank)

    copy = K["fork"](parent)
    send, args = mount(copy)
    before = copy.credit + copy.debit
    total = int(copy.stock.sum())
    counts = {x: 0, c: 0, b: 0}
    receiving = {x: False, c: False}
    funded = {}
    history = []
    # Save 40 lane turns after the original appointment. The stop bounds
    # storage only. The three budgets use their own events even if these move.
    for tick in range(1, 4 * k - 2 + 41):
        if tick in (21, 41, 61):
            copy = K["fork"](copy)
            send, args = mount(copy)
        assert not K["native"]().advance(*args, reverse, 1)
        after = copy.credit + copy.debit
        assert np.all((after >= before) & (after <= before + 3))
        assert copy.stock.min() >= 0 and int(copy.stock.sum()) == total
        frame = {
            u: copy.words(j)[before[j] :].tobytes().hex()
            for u, j in nodes.items()
            if before[j] != after[j]
        }
        history.append(frame)
        for name, v in zip("XBC", (x, b, c), strict=True):
            if v not in frame or name in funded or name not in config:
                continue
            entries = [z % 8 for z in bytes.fromhex(frame[v])]
            if v == b:
                counts[v] += entries.count(i)
                due = counts[v] == k
            elif entries[0] >= 3:
                assert min(entries) >= 3
                counts[v] += int(not receiving[v])
                receiving[v] = True
                due = v == x and counts[v] == 2 * k - 1
            else:
                assert max(entries) < 3
                due = v == c and receiving[v] and counts[v] == 2 * k + 3
                receiving[v] = False
            if due:
                stock = copy.stock.copy()
                stock[nodes[v]] += 1
                assert not send(nodes[v], True)
                assert np.array_equal(stock, copy.stock)
                assert np.array_equal(after, copy.credit + copy.debit)
                funded[name] = tick
                total += 1
        before = after
    return [funded, history]


def run(task):
    n, s, key, state, marks = task
    src = run_path(str(A["A"]["LAB"]["LAB"] / "acquire.py"))
    K = src["PRICE"]["K"]
    _, _, rings, chart, addresses = Q["LAB"]["layout"](n)
    parent, nodes, early = src["prepare"](
        n, bool(s), chart, addresses, rings, key, src["SP"]["RIG"]["TABLE"]
    )
    assert state == [
        [int(parent.stock[nodes[v]]), int(parent.hand[nodes[v]])] for v in sorted(chart)
    ]
    roles = sites(rings, chart)
    return [
        n,
        s,
        key,
        early,
        [
            [branch(K, parent, nodes, roles, chart, k, config, s) for config in CONFIGS]
            for k in range(1, len(marks) + 1)
        ],
    ]


def main():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    rows = [r for r in M["openings"]() if r[2][1] == "b"]
    assert len(rows) == 16
    with ProcessPoolExecutor(max_workers=4) as pool:
        data = list(pool.map(run, rows))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with FILE.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
    print(
        sum(len(row[-1]) for row in data) * len(CONFIGS),
        "trials",
        sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    main()
