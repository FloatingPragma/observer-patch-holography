"""Do further grants at 16 uncover both dates? Compare all continuation inputs."""
from itertools import product
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("contact.py")))
P = run_path(str(C["LOOP"] / "priority.py"))
step, reserve = P["step"], P["reserve"]
LIVE = "stock hand sent credit debit mask page offer ack known direct progress first".split()


def same_future(a, b):
    assert not a.remaining and not b.remaining
    assert a.a.bea == b.a.bea and a.a.sink == b.a.sink
    for attr in ("near", "priority"):
        assert (getattr(a.a, attr) == getattr(b.a, attr)).all()
    for attr in LIVE:
        assert (getattr(a, attr) == getattr(b, attr)).all(), attr
    assert (a.words(0) == b.words(0)).all()
    q = a.credit[0]
    assert (a.front[0, :q] == b.front[0, :q]).all()
    assert list(a.journal(0)) == list(b.journal(0))


def trial(base, rev, x, y, e, n):
    b = reserve(base, {14: 1, 48: 1, 0: n})
    paid = []
    for i in range(5):
        grants = [{14: x, 48: y}, {}, {14: 1-x, 48: 1-y, 0: n}, {}, {}][i]
        if i == 2:
            assert b.credit[0] == 259 + e and b.words(0)[-1] % 8 == 5
            if b.a.bea == 29:
                assert b.front[0, 257+e] == 240+x+y
                assert b.credit[29] == 240+x+y
        old = int(b.debit[0])
        step(b, {v: z for v, z in grants.items() if z}, limit=1, reverse=rev)
        paid.append(int(b.debit[0]) - old)
    assert paid == [3, 0, 3, 0, 3] and b.credit[0] == 262 + e
    return b


def check():
    scans = {}
    for peer in (29, 75):
        for ids, rev, name, src in P["BASE"]["peer_sources"](peer):
            if name not in P["LAB"]["SHORT"]:
                continue
            assert ids[16] == 0 and ids[peer] == peer and ids[14] == 14 and ids[48] == 48
            for e in (0, 1):
                base = P["cut"](src, ids, rev, e)
                by_amount = {}
                for n in (0, 6):
                    group, dated = {}, {}
                    for x, y in product((0, 1), repeat=2):
                        b = trial(base, rev, x, y, e, n)
                        group[x, y] = b
                    targets = [((1, 0), (0, 1))] if peer == 29 else [
                        ((0, y), (1, y)) for y in (0, 1)]
                    for a, b in targets:
                        same_future(group[a], group[b])
                    for (x, y), b in group.items():
                        step(b, reverse=rev)
                        assert b.settled
                        q = b.front[0, :b.credit[0]]
                        if peer == 29:
                            assert q[257+e] == 240+x+y
                        else:
                            assert (q[260+e], q[263+e]) == (144, 146-2*y)
                        home = (b.words(0).tobytes(), q.tobytes())
                        key = peer, name, e, x, y, n
                        assert scans.setdefault(key, home) == home
                        if n:
                            assert int(b.debit[0]) > by_amount[x, y]
                        else:
                            by_amount[x, y] = int(b.debit[0])
                        tag = x+y if peer == 29 else y
                        journal = list(b.journal(0))
                        assert dated.setdefault(tag, journal) == journal
    assert len(scans) == 64
    print("Both service orders, 128 trials. Full payments at 16 through the common continuation.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
