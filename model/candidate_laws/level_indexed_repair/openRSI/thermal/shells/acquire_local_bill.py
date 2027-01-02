"""Acquire the local spending experiments in LOCAL_BILL_PLAN.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "acquire_crossed.py"))
SITES = SOURCE["SITES"]
ENDS = (19, 40)
ABCD = ((520, 520, 0, 0), (0, 0, 182, 858), (536, 424, 0, 80), (532, 428, 1, 79))
DOUBLES = ((0, 0, 156, 884), (0, 0, 884, 156))
CONTROL = ((420, 580, 40, 0), (500, 500, 20, 20), (580, 420, 0, 40))
SPECIAL = ((2, 98, 1, 939), (0, 480, 2, 558), (0, 760, 1, 279))


def menu():
    original = [(x, 1040 - x, 0, 0) for x in range(0, 1041, 104)]
    others = [*ABCD[1:], *DOUBLES, *CONTROL, *SPECIAL, (0, 0, 1040, 0), (0, 0, 0, 1040)]
    for g in original + others:
        yield g, (), 0, 0
        yield g, ENDS, 1, 3
    for g in ABCD:
        for q in range(1, 7):
            yield g, (19,), 1, q
    for g in DOUBLES:
        for u in ENDS:
            for j in (93, 94):
                for q in (1, 2, 3):
                    yield g, (u,), j, q


def capture(deferred):
    base = run_path(str(HERE / "acquire_fronts.py"))
    for name, digest in base["PLAN"]["sha256"].items():
        assert sha256((SOURCE["LAW"] / name).read_bytes()).hexdigest() == digest
    sky = base["SKY"]
    lib = run_path(str(sky / "drives.py"))
    panel = lib["PANEL"]
    initial = json.loads(decompress((sky / "drives.json.gz").read_bytes()))
    saved = {
        tuple(r[:6]): (r, q[0])
        for r, q in zip(panel["records"](), initial, strict=True)
    }
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[u]) for u in lib["T"]["U"]]
        ends = [int(idx[u]) for u in ENDS]
        assert ends == [bank.a.bea, 0]

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def words(b, cut):
            return [
                b.words(u)[j:].tobytes().hex() for u, j in zip(loc, cut, strict=True)
            ]

        before = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and words(bank, before) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        start = positions(bank)
        lo = [int(bank.credit[i]) for i in ends]
        opening = [
            lo,
            bank.known[loc, ::-1].tolist(),
            bank.hand[loc].tolist(),
            int(bank.progress[0]) % 2,
            [i % 2 for i in loc],
        ]
        if deferred:

            def run(parent, grants, steps=-1):
                packet = {int(idx[u]): n for u, n in grants.items() if n}
                b = reserve(parent, packet)
                advance_reserved(b, packet, limit=steps, reverse=reverse)
                return b

            def observation(b):
                return [
                    words(b, start),
                    [
                        b.front[1 - i, lo[i] : int(b.credit[u])].tolist()
                        for i, u in enumerate(ends)
                    ],
                ]

            def signed_cut(b):
                return [observation(b), b.known[loc, ::-1].tolist()]

            def complete(b):
                assert (
                    b.settled and not b.remaining and all(b.stock[u] == 1 for u in loc)
                )
                return observation(b)

            def entry(b, u):
                i = loc.index(int(idx[u]))
                return positions(b)[i] - start[i]

            # The first fork holds no reservation naming a future allocation.
            first = run(bank, {8: 156, 23: 156}, 0)
            while entry(first, 23) < 399:
                advance_reserved(first, limit=1, reverse=reverse)
                assert not first.settled
            assert entry(first, 23) == 399 and not first.remaining
            shared = run(first, {}, 1)
            assert (
                entry(shared, 8) == 398
                and entry(shared, 23) == 402
                and not shared.remaining
            )
            rows = [signed_cut(first), signed_cut(shared)]
            for x in range(0, 729, 26):
                early = run(bank, {8: 156 + x, 23: 884 - x})
                stagger = run(first, {23: 728 - x}, 1)
                assert entry(stagger, 8) == 398
                local = run(stagger, {8: x})
                joint = run(shared, {8: x, 23: 728 - x})
                assert complete(early) == complete(local) == complete(joint)
                for b, t in ((local, 399), (joint, 402)):
                    for u, pay, cut in ((8, x, 398), (23, 728 - x, t)):
                        if pay:
                            slot = int(idx[u])
                            assert b.funding_log[
                                slot, start[loc.index(slot)] + cut
                            ] == (pay,)
                rows.append([x, *complete(early)])
            later = run(shared, {}, 1)
            assert entry(later, 8) == 400
            rows.append(complete(run(later, {8: 728})))
        else:
            rows = []
            for g, sites, j, q in menu():
                batch = {int(idx[u]): n for u, n in zip(SITES, g, strict=True) if n}
                targets = {int(idx[u]): q for u in sites}
                b = reserve(bank, {**batch, **targets})
                advance_reserved(b, batch, limit=0, reverse=reverse)
                cuts = []
                while targets:
                    advance_reserved(b, limit=1, reverse=reverse)
                    assert not b.settled
                    for k, u in enumerate(ends):
                        if u in targets and b.credit[u] - lo[k] == j:
                            pos = positions(b)
                            cut = pos[loc.index(u)]
                            advance_reserved(
                                b, {u: targets.pop(u)}, limit=0, reverse=reverse
                            )
                            assert b.funding_log[u, cut] == (q,)
                            cuts.append([ENDS[k], cut - start[loc.index(u)]])
                advance_reserved(b, reverse=reverse)
                assert (
                    b.settled and not b.remaining and all(b.stock[u] == 1 for u in loc)
                )
                marks = [
                    b.front[1 - i, lo[i] : int(b.credit[u])].tolist()
                    for i, u in enumerate(ends)
                ]
                rows.append([[g, sites, j, q], cuts, words(b, start), marks])
        print(key, reverse, len(rows), flush=True)
        if reverse:
            assert results[key] == [opening, rows]
        else:
            results[key] = [opening, rows]

    for row in lib["T"]["acquire"](
        jobs=SOURCE["KEYS"],
        orders=panel["orders"],
        stop_at=panel["stop"],
        after=inspect,
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in SOURCE["KEYS"]]


if __name__ == "__main__":
    deferred = "--deferred" in sys.argv[1:]
    flags = [arg for arg in sys.argv[1:] if arg != "--deferred"]
    if not __debug__ or flags not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent file.")
    raw = json.dumps(capture(deferred), separators=(",", ":")).encode()
    path = HERE / ("bill_fork.json.gz" if deferred else "local_bill.json.gz")
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    if flags:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
