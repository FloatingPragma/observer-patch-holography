"""Collect incoming originals as well as the signed books. See PAIR_MARK_PLAN.md."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "114a9905e3d5acde4f89bf7f865fb971b390310b7d1754db73a0109953b2bc9c"
FILE = HERE / "pair_mark.json.gz"
S = run_path(str(HERE / "second_payment.py"))
A, Z = S["A"], S["Z"]
R = Z["R"]


DELTA_PLAN = "6c9efad39ed9d005ff814deb36761c617c2b26788e5ece5df5766103e2227fbf"
DELTA = HERE / "return_difference.json.gz"
CYCLE = HERE / "lag_cycle.json.gz"
CYCLE_PLAN = "fbe516b5ded1666e2525434a35ce80a2e46578eb1bb1656631b34182abbadeee"
PANEL = (None, 4230, 3633, 1350, 1852)


def trial(source, j, back, later=False, bridge=False, cycle=False):
    from continuation import reserve, advance_reserved

    start = source.credit + source.debit
    program = Z["CASES"][j].copy()
    if bridge:
        program.append((3253, 3434, 1))
    t = reserve(source, [2893] + [u for u, v, n in program for _ in range(n)])
    advance_reserved(t, [2893], limit=0, reverse=back)
    pending = program.copy()
    cuts = []
    incoming = []
    target = 20 if j else 19
    assert t.credit[A] == 17
    while t.credit[A] < target:
        assert not t.settled
        credit = int(t.credit[A])
        advance_reserved(t, limit=1, reverse=back)
        for u, v, n in pending.copy():
            local = t.words(u)[start[u] :].tobytes()
            ready = any(w % 8 >= 3 and t.priority[u, w % 8 - 3] == v for w in local)
            if later and u == 3432:
                ready = any(w % 8 < 3 and t.near[u, w % 8] == A for w in local)
            if cycle and (u == 3249 or (u == 3070 and j == 8)):
                payee = 3070 if u == 3249 else 2899
                ready = any(w % 8 < 3 and t.near[u, w % 8] == payee for w in local)
            if ready:
                advance_reserved(t, [u] * n, limit=0, reverse=back)
                cuts.append([u, len(local), n])
                pending.remove((u, v, n))
        # A sender cannot receive during the half-service in which it pays.
        for w in t.words(A)[len(t.words(A)) - (int(t.credit[A]) - credit) :]:
            slot = int(w) % 8 - 3
            assert 0 <= slot < 3
            payer = int(t.priority[A, slot])
            credit += 1
            incoming.append([credit, payer, t.page[payer].tolist()])
    assert not pending and not t.remaining and t.credit[A] == target
    retained = t.page[A].tolist()
    advance_reserved(t, reverse=back)
    assert t.settled
    return [j, cuts, suffix(t, start), incoming, retained]


def suffix(t, start):
    import numpy as np

    return [
        [int(u), t.words(int(u))[start[u] :].tobytes().hex()]
        for u in np.flatnonzero(t.credit + t.debit > start)
    ]


def acquire(delta=False, cycle=False):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "PAIR_MARK_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, _ = R["A"]["load"]()
    if delta:
        assert (
            sha256((HERE / "RETURN_DIFFERENCE_PLAN.md").read_bytes()).hexdigest()
            == DELTA_PLAN
        )
    if cycle:
        assert (
            delta
            and sha256((HERE / "LAG_CYCLE_PLAN.md").read_bytes()).hexdigest()
            == CYCLE_PLAN
        )
    rows = []
    for rev, (pre, donors, held) in Z["baseline"]():
        for muted in (False,) if delta else (False, True):
            op = prepare(
                202, 496677, stock=1, seed=1477, reverse_priority=rev, mute_fifth=muted
            )
            assert (
                op.sink == sink
                and op.bea == 5
                and all(
                    list(op.near[u]) == links[u] and op.hand[u] == hand[u]
                    for u in links
                )
            )
            stock = op.stock.copy()
            stock[sorted(loads)] = 0
            for back in (False, True):

                def clear(t, batch):
                    start = t.credit + t.debit
                    advance_reserved(t, batch, reverse=back)
                    assert t.settled
                    return suffix(t, start)

                parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
                assert parent.settled and not np.any(parent.credit)
                low = reserve(parent, menu["low"])
                prefix = clear(low, menu["low"])
                base = reserve(
                    low, Counter(u for group in R["common"]() for u in group)
                )
                prep = [clear(base, g) for g in R["common"]()]
                series = []
                for h, _, _ in Z["panel"](pre, donors, held):
                    if delta and h not in PANEL:
                        continue
                    source = base if h is None else reserve(base, [h])
                    step = [] if h is None else clear(source, [h])
                    if delta:
                        variants = (False, True) if h in (None, 4230) else (False,)
                        tests = [
                            [extra, late, trial(source, j, back, late, extra, cycle)]
                            for extra, late, j in product(
                                variants,
                                (False, True),
                                ((4, 6, 8) if cycle else (4, 6, 8, 10)),
                            )
                        ]
                    else:
                        tests = [trial(source, j, back) for j in (0, 8)]
                    series.append([h, step, tests])
                results = [rev, muted, list(map(int, op.sources)), prefix, prep, series]
                print(rev, muted, back, len(series), flush=True)
                if back:
                    assert rows[-1] == results
                else:
                    rows.append(results)
    return rows


if __name__ == "__main__":
    delta = "--difference" in sys.argv
    if delta:
        sys.argv.remove("--difference")
    cycle = "--cycle" in sys.argv
    if cycle:
        sys.argv.remove("--cycle")
    path = CYCLE if cycle else DELTA if delta else FILE
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only writes an absent archive.")
    raw = json.dumps(acquire(delta or cycle, cycle), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
