"""Acquire the crossed donor exposures and the independently timed remote report."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "order_page/acquire.py"))
prior, physical, chart = parent["prior"]["prior"], parent["physical"], parent["chart"]
from acquire import Q, SITES  # noqa: E402


def next_site(site, door, step=1):
    sides = chart(site)
    return sides[(sides.index(door) + step) % 3]


def exposure(mesh, ids, roster, guide, source, rest, sham, original):
    s, u, t, b, w, z, p, r, y, end = guide
    x = next_site(u, t)
    d = next_site(x, u)
    clean = set(chart(d)) - set(guide) - set(chart(s)) - set(chart(t)) - {x}
    pilot = min(v for v in clean if not physical.drain(v // 2))
    standby = sorted(
        SITES
        - Q.keys()
        - set(guide)
        - set(chart(s))
        - set(chart(t))
        - set(chart(x))
        - {x, d, pilot}
    )[:3]
    assert len(standby) == 3
    names = {i: v for v, i in ids.items()}
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    for v in (u, b, w, z, p, r, y) if original else (u,):
        stock[ids[v]] = 1
    stock[ids[source]] = 0 if sham else rest
    for v, dest in [
        (s, u),
        (t, u),
        (b, t),
        (w, end),
        (z, p),
        (p, r),
        (r, y),
        (y, b),
        (x, u),
        (u, source),
        (pilot, d),
    ]:
        extra = int(v in (s, t)) - int(v == x) + int(v == u and sham and not rest)
        hand[ids[v]] = (chart(v).index(dest) + extra) % 3
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    science = [x] * 3 + ([u] * rest + standby[: 3 - rest] if sham else [source] * 3)
    funds = [ids[v] for v in science]
    bank = physical.reserve(cold, funds)
    physical.advance_reserved(bank, funds, limit=0)

    def entries(bank, old):
        frame = {}
        for j in map(int, np.flatnonzero(bank.credit + bank.debit != old)):
            v = names[j]
            doors = chart(v)
            payers = tuple(names[int(h)] for h in bank.priority[j] if h >= 0)
            assert set(payers) == {v for v in doors if not physical.drain(v // 2)}
            assert roster.setdefault(v, (doors, payers)) == (doors, payers)
            words = bank.words(j)[int(old[j]) :]
            for word in words:
                if word < 3:
                    assert bank.near[j, word] == ids[doors[word]]
            frame[v] = words.tobytes().hex()
        return frame

    prefix = []
    if sham:
        for _ in range(2):
            old = bank.credit + bank.debit
            assert parent["payment"](bank, ids[x]) == 0
            prefix.append(entries(bank, old))
    else:
        while bank.credit[ids[u]] < 2:
            assert not bank.settled
            old = bank.credit + bank.debit
            bank.advance(limit=1)
            if new := entries(bank, old):
                prefix.append(new)
    assert bank.credit[ids[u]] == (1 if sham else 2)
    assert not bank.credit[ids[d]] and not bank.credit[ids[pilot]]
    before = parent["prices"](bank, u, ids)
    queries = {}
    for split in (1, 2, 3):
        funds = [ids[u]] * 2 + [ids[pilot]] * 2
        test = physical.reserve(bank, funds)
        physical.advance_reserved(test, funds, limit=0)
        rounds = []
        for v in [u] * split + [x, pilot] + [u] * (3 - split) + [x]:
            old = test.credit + test.debit
            status = parent["payment"](test, ids[v])
            assert status in (0, 8)
            rounds.append((v, status, entries(test, old)))
        queries[split] = rounds
    return dict(
        x=x,
        receiver=d,
        pilot=pilot,
        grants=science,
        prefix=prefix,
        before=before,
        queries=queries,
    )


def run(width, original):
    guides = list(prior["guides"]())
    rosters = [{}, {}]
    cases = {}
    for order, roster in enumerate(rosters):
        mesh, ids, _ = prior["assemble"](width, order, False)
        for i, g in enumerate(guides):
            for label, source in (("S", g[0]), ("T", g[2])):
                for rest in (0, 1):
                    for sham in (0, 1):
                        cases[f"{i}/{order}/{label}/{rest}/{sham}"] = exposure(
                            mesh, ids, roster, g, source, rest, sham, original
                        )
    return dict(guides=guides, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    for original, file in ((True, "original-guide.json.gz"), (False, "books.json.gz")):
        data = run(4, original)
        assert data == run(7, original)
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        path = HERE / file
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as output:
                output.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(file, "96 openings, 288 queries; both physical collars agree.")
