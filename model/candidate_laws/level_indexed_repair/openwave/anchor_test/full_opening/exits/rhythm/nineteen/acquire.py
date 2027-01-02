"""Fresh bounded 1486 trials. Keep all signed payments and control reports."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
SHELLS = LAW / "openRSI/thermal/shells"
PLAN = "ddfb86332699e0939c37f3081f1aa92e186db72135161fc0b6cf3e7c43bd6d64"
SPLIT = "932fc0fe1feee3e172136fee4f89cc1395c63ff19512e6e15f77941d062d10b3"
LATER = "6bdc39517e65a646f6279ef6f2c5b86a5aa47fb857fc854d67e5316c7b5e1854"
PAIRS = [(520, 520, 0, 0), (0, 0, 182, 858)]


def capture(panel_test=False, extend=False):
    assert (
        sha256((HERE / "MATCHED.md").read_bytes()).hexdigest()
        == "2217bacf801374c86ca62f745c86e12f519eb45aa4427189c8b2f29bf62b8995"
    )
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    assert sha256((HERE / "SPLIT.md").read_bytes()).hexdigest() == SPLIT
    assert sha256((HERE / "LATER.md").read_bytes()).hexdigest() == LATER
    base = run_path(str(SHELLS / "acquire_fronts.py"))
    keys = run_path(str(SHELLS / "acquire_crossed.py"))["KEYS"]
    for name, digest in base["PLAN"]["sha256"].items():
        assert sha256((LAW / name).read_bytes()).hexdigest() == digest
    sky = base["SKY"]
    lib = run_path(str(sky / "drives.py"))
    panel = lib["PANEL"]
    raw = json.loads(decompress((sky / "drives.json.gz").read_bytes()))
    saved = {
        tuple(p[:6]): (p, q[0]) for p, q in zip(panel["records"](), raw, strict=True)
    }
    if panel_test:
        test = run_path(str(HERE / "threshold.py"))
        purchases = (test["grid"](),) * 2 if extend else test["purchases"]()
    results, controls, later, matched = {}, {}, {}, {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[u]) for u in lib["T"]["U"]]
        ends = [int(idx[v]) for v in (19, 40)]

        def pos(b):
            return [int(b.credit[v] + b.debit[v]) for v in loc]

        def new(b, start):
            return [
                b.words(u)[j:].tobytes().hex() for u, j in zip(loc, start, strict=True)
            ]

        cut = pos(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and new(bank, cut) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        start = pos(bank)
        lo = [int(bank.credit[v]) for v in ends]
        assert lo == [121, 122]
        rows, shifted = [], []
        extra = [bank.known[loc, ::-1].tolist(), bank.hand[loc].tolist()]
        more = []
        if panel_test:
            # Stop on the first completed intake covering the reading.
            # Save the signed prefixes at admission and at the reading.
            v = ends[0]
            for g, _, _ in purchases[int(key[0])]:
                batch = {
                    int(idx[u]): k for u, k in zip(test["SITES"], g, strict=True) if k
                }
                pair = []
                if extend:
                    control = reserve(bank, batch)
                    advance_reserved(control, batch, reverse=reverse)
                    assert control.settled and all(control.stock[u] == 1 for u in loc)
                    pair.append(new(control, start))
                for bid in (4, 1):
                    t = reserve(bank, {**batch, v: bid})
                    advance_reserved(t, batch, limit=0, reverse=reverse)
                    cut_books = None
                    for _ in range(100):
                        advance_reserved(t, limit=1, reverse=reverse)
                        issued = int(t.debit[v] - bank.debit[v])
                        received = int(t.credit[v]) - lo[0]
                        if (
                            cut_books is None
                            and received == 1
                            and issued == int(bid == 1)
                        ):
                            cut_books = new(t, start)
                            advance_reserved(t, {v: bid}, limit=0, reverse=reverse)
                        done = issued >= 6 if bid == 4 else issued + received >= 3
                        if done:
                            break
                    else:
                        raise AssertionError((g, bid))
                    assert cut_books is not None
                    pair.append([cut_books, new(t, start)])
                rows.append([g, *pair])
            if reverse:
                assert results[key] == rows
            else:
                results[key] = rows
            print(key, reverse, len(rows) * 2, "native prefixes", flush=True)
            return
        for g in (*PAIRS, (536, 424, 0, 80), (532, 428, 1, 79)):
            batch = {
                int(idx[u]): k for u, k in zip((3, 10, 8, 23), g, strict=True) if k
            }
            for n in (*range(6), "split", "later"):
                v = ends[0]
                total = {"split": 4, "later": 1}.get(n, n)
                t = reserve(bank, {**batch, v: total} if total else batch)
                advance_reserved(t, batch, limit=0, reverse=reverse)
                for _ in range(100):
                    if t.credit[v] > lo[0]:
                        break
                    advance_reserved(t, limit=1, reverse=reverse)
                assert int(t.credit[v]) == lo[0] + 1
                prefix = new(t, start)
                if n == "later":
                    advance_reserved(t, limit=1, reverse=reverse)
                    assert int(t.debit[v]) == int(bank.debit[v]) + 1
                    prefix = new(t, start)
                    advance_reserved(t, {v: 1}, reverse=reverse)
                elif n == "split":
                    advance_reserved(t, {v: 2}, limit=0, reverse=reverse)
                    for _ in range(100):
                        if t.credit[v] >= lo[0] + 2:
                            break
                        advance_reserved(t, limit=1, reverse=reverse)
                    assert int(t.credit[v]) == lo[0] + 2
                    prefix = [prefix, new(t, start)]
                    advance_reserved(t, {v: 2}, reverse=reverse)
                else:
                    advance_reserved(t, {v: n} if n else (), reverse=reverse)
                assert (
                    t.settled and not t.remaining and all(t.stock[u] == 1 for u in loc)
                )
                marks = [
                    t.front[1 - i, lo[i] : int(t.credit[u])].tolist()
                    for i, u in enumerate(ends)
                ]
                if g not in PAIRS:
                    more.append([g, n, prefix, new(t, start), marks])
                elif n == "later":
                    shifted.append([g, 1, prefix, new(t, start), marks])
                elif n == "split":
                    extra.append([g, [2, 2], prefix, new(t, start), marks])
                else:
                    rows.append([g, n, prefix, new(t, start), marks])
        if reverse:
            assert matched[key] == more
            assert results[key] == rows
            assert controls[key] == extra and later[key] == shifted
        else:
            matched[key] = more
            results[key] = rows
            controls[key] = extra
            later[key] = shifted
        total = len(rows) + len(extra[2:]) + len(shifted) + len(more)
        assert total == 32
        print(key, reverse, total, "trials", flush=True)

    for row in lib["T"]["acquire"](
        jobs=keys, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [
        json.dumps([[k, data[k]] for k in keys], separators=(",", ":")).encode()
        for data in ((results,) if panel_test else (results, controls, later, matched))
    ]


if __name__ == "__main__":
    flags = sys.argv[1:]
    if not __debug__ or flags not in (
        [],
        ["--record"],
        ["--panel"],
        ["--panel", "--record"],
        ["--extend"],
        ["--extend", "--record"],
    ):
        raise SystemExit(
            "Use assertions. --panel selects the crossed tests, --extend the new grid. --record creates absent archives."
        )
    extend = "--extend" in flags
    panel_test = "--panel" in flags or extend
    names = ("prefixes",) if panel_test else ("books", "split", "later", "matched")
    if extend:
        names = ("grid",)
    for name, data in zip(names, capture(panel_test, extend), strict=True):
        out = HERE / (name + ".json.gz")
        if "--record" in flags:
            with out.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert data == decompress(out.read_bytes())
        print(name, len(data), sha256(data).hexdigest())
