"""Separate two purchases whose responses agree under every adjacency polynomial."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "period.py"))
A, C = P["A"], P["C"]
SHA = "a9766f2367a41ecc6621835c1f998dd94f334b3aee11f2b78456dff6b795a4d1"
DOORS = (6, 12, 0)
GAP = 4923


def invisible(graph):
    v = [int(i == 22)-int(i == 24) for i in range(len(graph))]
    powers = [v]
    for _ in range(7):
        v = [sum(v[j] for j in row if j < len(v)) for row in graph]
        powers.append(v)
    for i, row in enumerate(zip(*powers, strict=True)):
        if i in (3, *DOORS):
            assert not any(row)
        assert row[7] == 10*row[5]-29*row[3]+20*row[1]
    assert powers[1][21] == 1 and powers[1][9] == -1


def remote(cal):
    # Eliminate every station except the three payers, independently of
    # their local calibration. Compare both readings for six far donors.
    graph = cal["graph"]
    outside = [i for i in range(len(graph)) if i not in DOORS]
    block = [[3*int(i == j)-graph[i].count(j) for j in outside] for i in outside]
    j = P["local"](cal)
    matrix = [[j[u, v] for v in DOORS] for u in DOORS]
    for trial in cal["trials"]:
        x = trial["source"]
        if x in (3, *DOORS):
            continue
        direct = P["solve"](block, [6480*int(i == x) for i in outside])
        z = dict(zip(outside, direct, strict=True))
        rhs = [sum(z.get(u, 0) for u in graph[v]) for v in DOORS]
        _, paid = C["totals"](A["local"](cal, trial, 3))
        q = P["solve"](matrix, paid)
        assert q == rhs and min(q) > 0 and sum(q) < 6480
        if x in (22, 24):
            assert paid == [1938, 1425, 1560]
            assert [79*k for k in q] == [138240, 52920, 62046]


def decode(receipts, train):
    """The schedule is hidden. Boundaries use only counts of credits at 3."""
    assert len(receipts) % GAP == 0
    words = [receipts[i:i+GAP] for i in range(0, len(receipts), GAP)]
    index, table = 16, {12: 22, 0: 24}
    if train:
        a, b, *words = words
        index = next(i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y)
        table = {a[index]: 22, b[index]: 24}
    return index+1, [table.get(w[index]) for w in words], [
        {12: 22, 0: 24}.get(w[16]) for w in words
    ]


def check():
    raw = lzma.decompress((HERE / "order.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    cal = A["load"](63427)
    invisible(cal["graph"])
    remote(cal)
    for seed, case in zip((63427, 63440, 63441, 63442, 63443), json.loads(raw), strict=True):
        assert case["graph"] == cal["graph"] and case["names"] == cal["names"]
        assert case["law"] == cal["law"] and case["options"] == dict(
            level=0, placement=1, seed=seed, stock=4,
            reverse_priority=seed != 63427 and bool(seed % 2))
        old = [bytes.fromhex(w) for w in case["opening"]]
        A["match"](case, old)
        if seed == 63427:
            assert case["opening"] == cal["opening"]
        stream = bytearray()
        counts, examples = {}, {}
        sources = []
        for trial in case["trials"]:
            source = trial["source"]
            words = A["tape"](trial)
            A["match"](case, words, old, source, 6480)
            old = words
            for v in (3, *DOORS):
                sent, received = C["totals"](words[v].translate(A["CODE"]))
                totals = sum(sent), sum(received)
                assert totals == counts.setdefault(v, totals)
            paid = bytes(DOORS[x-3] for x in A["local"](case, trial, 3) if x >= 3)
            assert len(paid) == GAP and [paid.count(i) for i in DOORS] == [1938, 1425, 1560]
            assert paid == examples.setdefault(source, paid)
            sources.append(source)
            stream.extend(paid)
        train = seed != 63427
        index, answers, transfer = decode(stream, train)
        if train:
            assert sources[:2] == [22, 24]
        target = sources[2:] if train else sources
        print(seed, index, answers, transfer)
        assert len(answers) == 4 and answers == target


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
