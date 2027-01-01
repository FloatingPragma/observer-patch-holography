"""Prepare M on its own entries and ask how many jobs the workers can pay for."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "matched/acquire.py"))
A = BASE["A"]
C1, M, C3, T = 6, 7, 10, 11


def extend(lab):
    app = BASE["T"]["TERM"]["BASE"]["opening"](lab)
    raw = A["prepare"](lab["level"], stock=1, reverse_priority=lab["reverse_priority"])
    ids = lab["ids"][:]
    leaf = ids[C3]
    turn = (raw.near[leaf].tolist().index(ids[M]) + 2) % 3
    tip = int(raw.near[leaf, turn])
    assert (
        tip not in ids and tip != app.sink and set(ids) & set(raw.near[tip]) == {leaf}
    )
    ids.append(tip)
    near, order = app.near.copy(), app.priority.copy()
    active, stock, hand = app.active.copy(), app.stock.copy(), app.hand.copy()
    active[tip], stock[tip] = True, 1
    hand[tip] = raw.near[tip].tolist().index(leaf)
    for u in (leaf, tip):
        near[u] = [v if v in ids else app.sink for v in raw.near[u]]
        peers = [v for v in raw.priority[u] if v in ids]
        order[u] = -1
        order[u, : len(peers)] = peers
    app = replace(app, near=near, priority=order, active=active, stock=stock, hand=hand)
    return app, ids


def trial(app, ids, offset, late, dose, reverse):
    m, h = ids[M], ids[1]
    b = A["reserve"](A["Settlement"](app), {m: 2 + dose})

    def reach(counter, target):
        while counter[m] < target:
            assert not b.settled
            b.advance(limit=1, reverse=reverse)
        assert counter[m] == target

    reach(b.credit if late else b.debit, offset + 7 + late)
    A["advance_reserved"](b, {m: 2}, limit=0)
    reach(b.debit, offset + 10)
    cuts = []
    if not dose and app.bea == h:
        cuts = [BASE["work"](b, ids, i) for i in range(len(ids))]
    A["advance_reserved"](b, {m: dose}, limit=0)
    if dose == 2 and app.bea == h and len(ids) == 12:
        # On comparison copies, stop H after two and three more P receipts.
        slot = 3 + app.priority[h].tolist().index(ids[0])
        start = b.words(h).tolist().count(slot)
        for k in (2, 3):
            while b.words(h).tolist().count(slot) < start + k:
                assert not b.settled
                b.advance(limit=1, reverse=reverse)
            cuts.append(BASE["work"](b, ids, 1))
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining and b.stock[app.sink] == 2050 + dose
    assert (b.stock[ids] == 1).all()
    assert all(u == m for u, v in b.funding_log)
    log = [[v, *batch] for (u, v), batch in b.funding_log.items()]
    words = [b.words(i).tobytes().hex() for i in ids]
    marks = [b.front[k, : b.credit[u]].tolist() for k, u in enumerate((0, app.bea))]
    return log, words, marks, cuts


def panel(app, ids, offset):
    rows = {}
    for dose in range(4) if len(ids) == 12 else (2,):
        for late in (0, 1):
            row = rows[f"{dose}/{late}"] = {}
            for peer in (1, 2, 4, M, 9, T) if len(ids) == 12 else (1,):
                args = replace(app, bea=ids[peer]), ids, offset, late, dose
                log, words, marks, cuts = trial(*args, False)
                assert (log, words, marks, cuts) == trial(*args, True)
                if peer == 1:
                    row.update(log=log, words=words, work=cuts)
                assert log == row["log"] and words == row["words"]
                row[str(peer)] = marks
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    path = HERE.parents[1]
    raw = decompress((path / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(path / "check.py"))["HASH"]
    results = []
    for lab in json.loads(raw):
        if (lab["side"], lab["extension"]) != (2, 1):
            continue
        a, ids = extend(lab)
        layout = dict(
            ids=ids,
            near=a.near[ids].tolist(),
            priority=a.priority[ids].tolist(),
            hand=a.hand[ids].tolist(),
        )
        old = BASE["T"]["TERM"]["BASE"]["opening"](lab)
        results.append(
            [layout, panel(a, ids, 0), panel(a, ids, 24), panel(old, lab["ids"], 0)]
        )
        print(lab["level"], lab["reverse_priority"], flush=True)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
