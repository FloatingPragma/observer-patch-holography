"""Two optional local exchanges before release. No additional funding."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "acquire.py"))
A = BASE["A"]
P, H, C1, M, C3, R = 0, 1, 6, 7, 10, 11
PEERS = (1, 2, 4, 7, 9, R)


def opening(lab):
    app = BASE["T"]["TERM"]["BASE"]["opening"](lab)
    raw = A["prepare"](lab["level"], stock=1, reverse_priority=lab["reverse_priority"])
    ids = lab["ids"][:]
    leaf = ids[C1]
    turn = (raw.near[leaf].tolist().index(ids[H]) + 1) % 3
    tip = int(raw.near[leaf, turn])
    assert (
        tip not in ids and tip != app.sink and set(ids) & set(raw.near[tip]) == {leaf}
    )
    ids.append(tip)
    near, order = app.near.copy(), app.priority.copy()
    active, stock, hand = app.active.copy(), app.stock.copy(), app.hand.copy()
    active[tip], stock[tip] = True, 1
    for u in (leaf, tip):
        near[u] = [v if v in ids else app.sink for v in raw.near[u]]
        peers = [v for v in raw.priority[u] if v in ids]
        order[u] = -1
        order[u, : len(peers)] = peers
    for u, v in [(C1, R), (R, C1), (M, C3), (C3, M)]:
        hand[ids[u]] = near[ids[u]].tolist().index(ids[v])
    stock[ids[C1]] += 1
    stock[ids[M]] += 2
    stock[ids[C3]] += 2
    app = replace(app, near=near, priority=order, active=active, stock=stock, hand=hand)
    return app, ids


def trial(app, ids, script, rev):
    b = A["Settlement"](app)
    device = BASE["M"]["Lab"](b, dict(enumerate(ids)))
    device.command([ids[u] for u in script])
    assert (b.stock == app.stock).all()
    tests = []
    if app.bea == ids[H]:
        tests = [BASE["work"](b, ids, i) for i in range(12)]
        for n in (9, 12):
            while b.debit[ids[P]] < n:
                b.advance(limit=1, reverse=rev)
            assert b.debit[ids[P]] == n
            tests.append(BASE["work"](b, ids, H))
    b.advance(reverse=rev)
    assert b.settled and (b.stock[ids] == 1).all() and b.stock[app.sink] == 2053
    words = [b.words(i).tobytes().hex() for i in ids]
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, app.bea))]
    return words, marks, tests


def panel(lab):
    app, ids = opening(lab)
    layout = dict(
        ids=ids,
        near=app.near[ids].tolist(),
        priority=app.priority[ids].tolist(),
        stock=app.stock[ids].tolist(),
        hand=app.hand[ids].tolist(),
    )
    data = {}
    both = [
        s
        for s in permutations((M, C3, C1, R))
        if s.index(M) < s.index(C3) and s.index(C1) < s.index(R)
    ]
    assert len(both) == 6
    for script in [(), (M, C3), (C1, R), *both]:
        row = data.setdefault(str(int(M in script)) + str(int(C1 in script)), {})
        for peer in PEERS:
            opened = replace(app, bea=ids[peer])
            result = trial(opened, ids, script, False)
            assert result == trial(opened, ids, script, True)
            words, marks, tests = result
            assert row.setdefault("words", words) == words
            assert row.setdefault(str(peer), marks) == marks
            if peer == H:
                assert row.setdefault("tests", tests) == tests
    print(lab["level"], lab["reverse_priority"], flush=True)
    return [layout, data]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    root = HERE.parents[3]
    raw = decompress((root / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(root / "check.py"))["HASH"]
    panels = [
        panel(lab) for lab in json.loads(raw) if lab["side"] == lab["extension"] == 2
    ]
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "pairs.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(f.read_bytes()) == raw
    print(sha256(raw).hexdigest())
