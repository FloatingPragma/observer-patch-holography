"""An outside observer compares a response and a reference from one fork."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
ACQUIRE = run_path(str(HERE / "acquire.py"))
BASE = run_path(str(ACQUIRE["REGION"] / "exchange.py"))
# Ring, reference switch index, test excursion, reference excursion,
# and three outward routes. Used on whole Levels 1 to 4.
RINGS = {
    1: ((1, 8, 25, 32, 39, 34, 97, 104, 69, 20, 23, 16), 3, (6, 5, 18), (17, 22), [(70, 67, 106, 145, 124, 77, 66), (111, 106, 145, 124, 77, 66, 107), (102, 99, 130, 155, 148, 109, 98)]),
    2: ((1, 6, 5, 28, 31, 24, 13, 50, 55, 52, 59, 62, 57, 34, 39, 32), 5, (64, 129, 96), (3, 36), [(42, 47, 44, 115, 124, 101, 102), (195, 216, 205, 42, 47, 44, 115), (48, 9, 160, 225, 192, 49, 8)]),
    3: ((1, 6, 5, 28, 31, 24, 13, 146, 151, 148, 155, 158, 153, 130, 135, 128), 5, (256, 513, 384), (3, 132), [(138, 143, 140, 403, 412, 389, 390), (243, 252, 229, 138, 143, 140, 403), (144, 9, 96, 49, 200, 241, 246)]),
    4: ((1, 6, 5, 28, 31, 24, 13, 530, 535, 532, 539, 542, 537, 514, 519, 512), 5, (1024, 2049, 1536), (3, 516), [(522, 527, 524, 1555, 1564, 1541, 1542), (627, 636, 613, 522, 527, 524, 1555), (528, 9, 96, 49, 584, 625, 630)]),
}


def base(a, i, j, d):
    """Reuse the two reader preparation. Divert 31's initial unit into collection."""
    mesh = BASE["prepare_trial"](a, (2, 1))
    h = mesh.hand
    h[36] = 1
    h[18], h[17] = (0, 2, 1)[i], 0
    h[2], h[1], h[4] = (0, 2, 2)[j], (0, 0, 2)[j], 0
    h[5], h[8], h[7] = (1, 2, 2)[d], (0, 1, 2)[d], (0, 0, 1)[d]
    v = (5, 8, 7)[d]
    return (mesh, (0, 5, 8)[d], (8, 7, 2)[d], v, (16, 25, 20)[d],
            [2, 0, 18, 36, 14], (4, 1))


def ring(a, i, j, d):
    order, k, (x, y, z), (p, q), ends = RINGS[a.level]
    pos = len(order)//2 + 2 - d
    fork, receiver = order[0], order[pos]
    stock, h = a.stock.copy(), a.hand.copy()
    stock[fork] = 3

    def pay(u, v, divert=False):
        h[u] = (a.near[u].tolist().index(v) - int(divert)) % 3

    pay(fork, order[1])
    pay(x, fork, i > 0)
    pay(y, x, i == 2)
    pay(z, y)
    pay(p, order[k], j == 2)
    pay(q, p)
    for t in range(1, pos):
        pay(order[t], order[t+1], t == k and j > 0)
    for t in range(len(order)-1, pos, -1):
        pay(order[t], order[t-1])
    pay(receiver, ends[d][0])
    for u, v in zip(ends[d], ends[d][1:]):
        pay(u, v)
    busy = set(order + (x, y, z, p, q) + ends[d])
    spare = [u for u in range(0, a.sink, 2) if a.active[u] and u not in busy]
    return (replace(a, stock=stock, hand=h), order[pos+1], order[pos-1],
            receiver, ends[d][0], [x, order[1], *spare[:3]], (1, 2))


def observe(run, u, v, detector, outside, bits):
    entries = iter(run.journal(detector))
    opening, first, second, third = (next(entries) for _ in range(4))
    assert opening["stock"] == 1 and first["kind"] == "credit"
    tie = second["kind"] == "credit"
    other, issue = (second, third) if tie else (third, second)
    assert other["kind"] == "credit" and issue["kind"] == "debit"
    peers = [first["peer"], other["peer"]]
    direct, reference = run.a.address(u), run.a.address(v)
    assert peers in ([direct, reference], [reference, direct])
    sign = 0 if tie else (-1 if peers[0] == direct else 1)
    if bits:
        test, ref = bits
        notice = next(row for row in run.journal(outside) if row["kind"] == "credit")
        assert notice["contact"] == issue["contact"]
        assert notice["packetLabels"] & (test | ref) == {-1: test, 0: test | ref, 1: ref}[sign]
    return sign


def separate_mark(prepare, settlement):
    """Does the order also change on Ada's own book with an outside mark?"""
    a = prepare(0, stock=1)
    results = []
    for reverse in (False, True):
        previous = None
        for arm in (0, 2):
            mesh = BASE["prepare_trial"](a, (2, 0))
            mesh.hand[18] = arm
            mesh.stock[6] = 2
            mesh.hand[12] = 0
            if reverse:
                mesh = replace(mesh, priority=ACQUIRE["opposite"](mesh.priority))
            run = settlement(mesh).advance(reverse=reverse)
            assert run.settled
            ada = list(run.journal(0))
            mark = list(run.journal(3))
            assert ada[2]["contact"] == [["0", 0], 1, 1]
            assert mark[4]["contact"] == [["1", 1], 2, 1]
            reply = [["5", 1], 2, 2]
            expected = [reply, mark[4]["contact"]]
            assert [ada[3]["contact"], ada[5]["contact"]] == (expected[::-1] if arm else expected)
            assert [ada[k]["kind"] for k in (3, 4, 5)] == ["credit", "debit", "credit"]
            common = [ada[:3]] + [list(run.journal(u)) for u in (3, 6, 9, 12, 21, 11)]
            if previous is not None:
                assert previous == common
            previous = common
            results.append((arm, run.words(0).tolist()))
    return results


def sweep(level, prepare, settlement):
    a = prepare(level, stock=1)
    scores = {}
    anchor = None
    for i, j, d in product(range(3), repeat=3):
        build = ring if level else base
        mesh, u, v, detector, outside, sources, bits = build(a, i, j, d)
        observed = set()
        for labelled, reverse in product((False, True), repeat=2):
            trial = mesh
            if labelled:
                mask = mesh.mask.copy()
                mask.fill(0)
                mask[sources] = [1, 2, 4, 8, 16]
                trial = replace(mesh, mask=mask, sources=sources)
            if reverse:
                trial = replace(trial, priority=ACQUIRE["opposite"](trial.priority))
            run = settlement(trial).advance(reverse=reverse)
            assert run.settled
            observed.add(observe(run, u, v, detector, outside, bits if labelled else None))
            if level == j == d == 0 and i in (0, 2) and not (labelled or reverse):
                books = [list(run.journal(t)) for t in (0, 11, 14, 13, 2, 7, 8)]
                if i == 0:
                    anchor = books
                else:
                    assert books == anchor
        score, = observed
        scores[i, j, d] = score
    return scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, prepare

    print(separate_mark(prepare, Settlement))
    for level in range(5):
        print(level, sweep(level, prepare, Settlement))
