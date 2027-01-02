"""One mobile pulse and the independent job assays. See LOAD_ECHO_PLAN.md."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire_third_grant.py"))
A = LAB["A"]
PLAN = "3c70346549d080c8dcf6efc928f551529b76cf392b6d4d1d3b1aeed71f37cd28"
FILE = HERE / "load_echo.json.gz"
SETTINGS = ((), (1852,), (720,), (1350,), (1350, 1852), (1350, 720))
STAGES = ((0, 0),) + tuple((j, k) for j in range(2, 6) for k in (3, 5))


def schedule(arm, j, k):
    setup = (arm,) if arm else ()
    if k:
        setup += LAB["PROGRAMS"][j]
    if k == 5:
        setup += ((1354, 720),)
    return setup


CROSS_PLAN = "06dabb1b80fec9ad34feec9fb1262fdbddf9b9073f54189b422edb79b641dcb7"
CROSS_FILE = HERE / "crossing_return.json.gz"
EARLY = ((), (4230,), (1350,), (1852,), (1350, 1852))


def common(arm=(), program=2):
    return schedule(arm, program, 5) + ((1475,) * 15,)


def select(links, hand, loads, trials):
    lab = run_path(str(HERE / "aperture.py"))
    doors, empty = lab["start"](links, hand, loads, trials, "low", False)
    for batch in common():
        for u in batch:
            chain = lab["path"](links, doors, empty, u)
            empty.remove(chain[-1])
            for v in chain[:-1]:
                doors[v] = (doors[v] + 1) % 3
    return [h for h in sorted(links) if lab["path"](links, doors, empty, h)[-1] == 4230]


def acquire(crossing=False):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    sink, links, hand, _, loads, menu, stored = A["load"]()
    assert sha256((HERE / "LOAD_ECHO_PLAN.md").read_bytes()).hexdigest() == PLAN
    assert len(loads) == 265 and all(u % 2 == 0 for u in loads)
    data = []
    for rev, trials in stored:
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and a.bea == 5
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        stocks = a.stock.copy()
        stocks[sorted(loads)] = 0
        if crossing:
            assert (
                sha256((HERE / "CROSSING_RETURN_PLAN.md").read_bytes()).hexdigest()
                == CROSS_PLAN
            )
            donors = select(links, hand, loads, trials)
        for reverse in (False, True):
            quiet = Settlement(replace(a, stock=stocks))
            quiet.advance(reverse=reverse)
            assert quiet.settled and not len(quiet.tape)
            bank = reserve(quiet, menu["low"])
            advance_reserved(bank, menu["low"], reverse=reverse)
            assert bank.settled and not bank.remaining
            w = A["words"](trials, "low", False)
            assert all(bank.words(u).tobytes() == w.get(u, b"") for u in links)

            def pay(b, grants, limit=-1):
                cut = b.debit + b.credit
                advance_reserved(b, grants, reverse=reverse, limit=limit)
                assert limit > 0 or b.settled
                return [
                    [int(u), b.words(int(u))[cut[u] :].tobytes().hex()]
                    for u in np.flatnonzero(b.debit + b.credit > cut)
                ]

            def assay(parent):
                probe = reserve(parent, sorted(loads))
                return pay(probe, sorted(loads), 1 + int(probe.progress[0] % 2))

            def previous():
                rows = []
                for j, k in STAGES:
                    for arm in SETTINGS:
                        steps = schedule(arm, j, k)
                        b = reserve(
                            bank, Counter(u for g in steps + ((649,),) for u in g)
                        )
                        prep = [pay(b, g) for g in steps]
                        first = assay(b)
                        pulse = pay(b, [649])
                        assert not b.remaining and b.settled
                        last = assay(b)
                        rows.append([j, k, arm, prep, first, pulse, last])
                return rows

            def series():
                def setup(batches):
                    b = reserve(bank, Counter(v for batch in batches for v in batch))
                    prep = [pay(b, g) for g in batches]
                    assert b.settled and not b.remaining
                    return b, prep

                def launch(base):
                    tests = assay(base)
                    b = reserve(base, [2893])
                    pulse = pay(b, [2893])
                    assert b.settled and not b.remaining
                    # Known reader marks never decrease. A final zero rules
                    # out any such incoming mark, even before discard.
                    reader = [
                        int(b.mask[3251]),
                        *b.known[3251].tolist(),
                        *b.page[3251].tolist(),
                    ]
                    return [tests, pulse, reader]

                b, prep = setup(common())
                rows = []
                for u in donors:
                    case = reserve(b, [u])
                    payment = pay(case, [u])
                    rows.append([u, payment, launch(case)])
                held = []
                for j in range(2, 6):
                    for arm in EARLY:
                        case, pre = setup(common(arm, j))
                        held.append([j, arm, pre, launch(case)])
                return [prep, rows, held]

            rows = series() if crossing else previous()
            size = len(rows[1]) + len(rows[2]) if crossing else len(rows)
            print("Priority and traversal", rev, reverse, size, flush=True)
            if reverse:
                assert data[-1] == [rev, rows]
            else:
                data.append([rev, rows])
    return data


if __name__ == "__main__":
    args = sys.argv[1:]
    cross = "--crossing" in args
    if cross:
        args.remove("--crossing")
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --crossing for 3251. --record only creates new archives."
        )
    raw = json.dumps(acquire(cross), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = CROSS_FILE if cross else FILE
    if args:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
