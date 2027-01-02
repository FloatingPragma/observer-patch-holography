"""Native return comparisons, including a control with no grant during repair."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def until(bank, grant, observer, target, reverse):
    from continuation import advance_reserved

    advance_reserved(bank, [grant], limit=1, reverse=reverse)
    while bank.credit[observer] < target:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)


def books_at_cut(bank, excluded, rev, marked=False):
    import numpy as np

    touched = np.flatnonzero(bank.credit + bank.debit).tolist()
    assert not set(touched).intersection([bank.a.sink, *excluded])
    books = []
    for v in touched:
        words = bank.words(v).copy()
        assert not (words & (120 if marked else 248)).any()
        if rev:
            incoming = (words & 7) >= 3
            size = int((bank.a.priority[v] >= 0).sum())
            words[incoming] = (words[incoming] & 248) + (5 + size - (words[incoming] & 7))
        books.append([v, words.tobytes().hex()])
    return books


def balanced(start, excluded, rev, reverse):
    from continuation import reserve
    from engine import Settlement

    rows = []
    s, u = 5298, 5521
    for i, j, k, l in product(range(3), range(2), range(2), range(3)):
        hand = start.hand.copy()
        hand[[5247, 5200, 5152, 5307]] = [(0, 2, 1)[i], 1-j, 2*k, 2-l]
        clean = Settlement(replace(start, hand=hand)).advance(reverse=reverse)
        assert clean.settled and not len(clean.tape)
        case = [[i, j, k, l]]
        for extra in (False, True):
            bank = reserve(clean, [s, u] if extra else [s])
            until(bank, s, u, 1 if extra else 3, reverse)
            if extra:
                assert not bank.debit[u]
                until(bank, u, u, 2, reverse)
                assert bank.debit[u] == 2
            case.append(books_at_cut(bank, excluded, rev))
            bank.advance(reverse=reverse)
            assert bank.settled and not bank.remaining
        # The fifth posting after clearance separates one return from two.
        window = bank.words(u)[:5]
        case.append(window.tobytes().hex())  # raw slots in this priority
        rows.append(case)
    return rows


def seven(hand, u, i, j, k):
    hand[[4478, 4361, 4410]] = [1, 1, 0]
    for v, digits in ((4363, "2100000"), (4378, "2221000"), (4366, "0000021")):
        hand[v] = int(digits[i+3])
    for v, digits in ((4455, "1022222"), (4450, "1110222"), (4405, "0000021")):
        hand[v] = int(digits[j+3])
    if u == 4468:
        changes = [{4447: 0}, {4425: 1, 4447: 2}, {4447: 2}, {4444: 1}, {4444: 0},
                   {4435: 0}, {4524: 0}, {4425: 1, 4524: 2}, {4430: 0}, {4425: 1},
                   {}, {4425: 2}, {4425: 2, 4514: 2}]
        for v, d in changes[k+6].items():
            hand[v] = d


def nested(start, excluded, rev, reverse, treatment=None, *, wide=False):
    from engine import Settlement

    rows = []
    m = 3 if wide else 1
    options = range(-m, m+1)
    for u in ((4452, 4468) if treatment is None else (4468,)):
        ks = (0,) if u == 4452 else range(-2*m, 2*m+1)
        for i, j, k in product(options, options, ks):
            hand = start.hand.copy()
            if wide:
                seven(hand, u, i, j, k)
            else:
                hand[4378] = 1 - i
                hand[[4455, 4450]] = [(0, 0), (2, 0), (2, 2)][j+1]
                hand[[4425, 4527, 4514]] = [
                    (1, 1, 0), (1, 0, 0), (0, 0, 0), (2, 0, 0), (2, 0, 2)
                ][k+2]
            case = [[u, i, j, k]]
            for units in ((2, 3) if treatment is None else (3,)):
                stock = start.stock.copy()
                stock[u] = units
                if treatment in ("marked", "muted"):
                    stock[4410] = 2
                    hand[4410], hand[4405] = 0, 2
                bank = Settlement(replace(start, hand=hand, stock=stock))
                while bank.credit[u] < 4 - units:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=reverse)
                case.append(books_at_cut(bank, excluded, rev, treatment is not None))
                bank.advance(reverse=reverse)
                assert bank.settled
                case.append(bank.words(u)[:4].tobytes().hex())
            rows.append(case)
    return rows


def marks(start, rev, reverse):
    from opening import prepare

    results = []
    for treatment in ("bare", "marked", "muted"):
        other = prepare(4, 2061, seed=1477, stock=1, reverse_priority=rev,
                        mute_fifth=treatment == "muted")
        for field in ("near", "hand", "priority", "active"):
            assert (getattr(start, field) == getattr(other, field)).all()
        assert other.sources[-1] == 4410 and other.bea == start.bea
        excluded = [0, other.bea, *other.sources[:-1]]
        results.append(nested(other, excluded, rev, reverse, treatment))
    return results


def capture(mode):
    import numpy as np
    sys.path.insert(0, str(HERE.parents[1]))
    from continuation import reserve
    from engine import Settlement
    from opening import prepare

    data = decompress((HERE / "local.json.gz").read_bytes())
    assert sha256(data).hexdigest() == run_path(str(HERE / "local.py"))["DIGEST"]
    _, sink, excluded, header, panel = json.loads(data)[0]
    rows = []
    for rev in (False, True):
        start = prepare(4, 0, seed=1477, stock=1, reverse_priority=rev)
        assert [0, start.bea, *start.sources] == excluded and start.sink == sink
        assert header == [
            [u, *map(int, start.near[u]), int(start.hand[u])]
            for u in np.flatnonzero(start.active).tolist()
        ]
        for reverse in (False, True):
            if mode != "fork":
                if mode == "mark":
                    cases = marks(start, rev, reverse)
                elif mode == "seven":
                    cases = nested(start, excluded, rev, reverse, wide=True)
                else:
                    run = balanced if mode == "balance" else nested
                    cases = run(start, excluded, rev, reverse)
                if reverse:
                    assert rows[-1] == cases
                else:
                    rows.append(cases)
                continue
            clean = Settlement(start).advance(reverse=reverse)
            assert clean.settled and not len(clean.tape)
            cases = []
            for s, _ in panel:
                for u in (5357, 5521):
                    bank = reserve(clean, [s, u])
                    until(bank, s, u, 1, reverse)
                    assert not bank.debit[u]
                    until(bank, u, u, 2, reverse)
                    assert bank.debit[u] == 2
                    assert bank.credit[u] == 2
                    cases.append([s, u, books_at_cut(bank, excluded, rev)])
                    bank.advance(reverse=reverse)
                    assert bank.settled and not bank.remaining
            print(rev, reverse, len(cases), flush=True)
            if rows:
                assert cases == rows
            rows = cases
    return rows


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fork", "balance", "nested", "mark", "seven"), default="fork", nargs="?")
    parser.add_argument("--record", action="store_true", help="create only an absent archive")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.dumps(capture(args.mode), separators=(",", ":")).encode()
    file = HERE / (args.mode + ".json.gz")
    if args.record:
        with file.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert data == decompress(file.read_bytes())
    print(len(data), sha256(data).hexdigest())
