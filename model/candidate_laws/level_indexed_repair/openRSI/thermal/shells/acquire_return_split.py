"""Reciprocal echo tests at the same 3251 preparations as the single pulse."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "acquire_load_echo.py"))
PLAN = "27ef43869e5aef61a432395f76f6a522e4b82603196cf62be32c542e9459ae3d"
FILE = HERE / "return_split.json.gz"
DONORS = (None, 4230, 3633, 1350, 1852)


def calibration(links, hand, loads, trials):
    a = run_path(str(HERE / "aperture.py"))
    edges = set()
    doors = {}
    for h in DONORS:
        d, e = a["start"](links, hand, loads, trials, "low", False)
        for group in RUN["common"]() + (((h,),) if h is not None else ()):
            for u in group:
                p = a["path"](links, d, e, u)
                e.remove(p[-1])
                for x in p[:-1]:
                    d[x] = (d[x] + 1) % 3
        p = a["path"](links, d, e, 2893)
        i, _, j = [n for n, v in enumerate(p) if v == 3251]
        edges.update(
            tuple(sorted(pair)) for pair in zip(p[i:j], p[i + 1 : j + 1], strict=True)
        )
        doors[h] = d
    centres = sorted(
        u for u in links if sum(tuple(sorted((u, v))) in edges for v in links[u]) >= 2
    )
    assert len(edges) == 36 and len(centres) == 26
    return centres, doors


def acquire():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "RETURN_SPLIT_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, stored = RUN["A"]["load"]()
    results = []
    for rev, trials in stored:
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        stock = op.stock.copy()
        stock[sorted(loads)] = 0
        centres, doors = calibration(links, hand, loads, trials)
        for back in (False, True):
            parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
            b = reserve(parent, menu["low"])
            advance_reserved(b, menu["low"], reverse=back)
            low = RUN["A"]["words"](trials, "low", False)
            assert b.settled and all(
                b.words(u).tobytes() == low.get(u, b"") for u in links
            )
            common = reserve(b, Counter(u for g in RUN["common"]() for u in g))
            for grants in RUN["common"]():
                advance_reserved(common, grants, reverse=back)
            assert common.settled and not common.remaining
            rows = []
            for h in DONORS:
                base = common
                if h is not None:
                    base = reserve(common, [h])
                    advance_reserved(base, [h], reverse=back)
                assert base.settled and all(base.hand[u] == doors[h][u] for u in links)
                size = base.credit + base.debit
                for u in centres:
                    vs = links[u]
                    assert all(base.stock[v] == 1 for v in [u, *vs])
                    need = [(links[v].index(u) - doors[h][v]) % 3 for v in vs]
                    cases = [[2, 2, 2], need]
                    if any(need):
                        omit = need.copy()
                        omit[next(i for i, n in enumerate(need) if n)] = 0
                        cases.append(omit)
                    for counts in cases:
                        grants = dict(zip(vs, counts, strict=True))
                        lab = reserve(base, {u: 3, **grants})
                        advance_reserved(
                            lab,
                            {u: 3},
                            limit=1 + int(lab.progress[0] % 2 != u % 2),
                            reverse=back,
                        )
                        assert lab.debit[u] == base.debit[u] + 3
                        assert all(lab.credit[v] == base.credit[v] + 1 for v in vs)
                        advance_reserved(lab, grants, limit=1, reverse=back)
                        assert not lab.remaining
                        near = [lab.words(v)[size[v] :].tobytes().hex() for v in vs]
                        advance_reserved(lab, limit=1, reverse=back)
                        word = lab.words(u)[size[u] :].tobytes()
                        k = next(i for i, x in enumerate(word) if i >= 3 and x % 8 < 3)
                        rows.append([h, u, counts, word[: k + 1].hex(), near])
            print(rev, back, len(rows), flush=True)
            if back:
                assert results[-1] == [rev, rows]
            else:
                results.append([rev, rows])
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only writes a new archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
