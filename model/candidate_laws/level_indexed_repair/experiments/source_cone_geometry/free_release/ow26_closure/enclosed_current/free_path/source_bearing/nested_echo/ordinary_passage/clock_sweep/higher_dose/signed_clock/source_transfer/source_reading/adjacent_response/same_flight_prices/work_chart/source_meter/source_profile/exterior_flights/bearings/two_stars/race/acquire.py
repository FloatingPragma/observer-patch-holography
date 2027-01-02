"""Compare ordinary and passively registered copies on the same three preparations."""
from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "forecast.py"))
LAB = run_path(str(D["INSERT"] / "acquire.py"))
A, S, step = LAB["A"], LAB["S"], LAB["step"]
PAIRS = ((18, 7), (18, 33), (16, 7))
LOCAL = (7, 9, 16, 18, 33, 52)


def peer_openings(anchor, peer):
    # Swap whole homes with 0, including the two earlier purchases at 18 and 0.
    a = A["prepare"](202, seed=1477)
    idx = np.arange(a.sink+1, dtype=np.int32)
    idx[[0, 1, anchor, anchor+1]] = [anchor, anchor+1, 0, 1]
    stock = np.zeros_like(a.stock)
    stock[list(A["layers"](a))] = 1
    names = a.names.copy()
    names[0], names[anchor//2] = names[anchor//2], names[0]
    priority = a.priority[idx]
    mesh = replace(a, names=names, bea=peer, sources=[int(idx[u]) for u in a.sources],
                   near=idx[a.near[idx]], priority=np.where(priority < 0, -1, idx[priority]),
                   stock=stock[idx], mask=np.zeros_like(a.mask), hand=a.hand[idx], active=a.active[idx])
    quiet = A["Settlement"](mesh).advance()
    for rev in (False, True):
        start, _ = S["E"]["shot"](quiet, int(idx[5]), 97, reverse=rev)
        u, v = int(idx[9]), int(idx[18])
        mid = A["reserve"](start, {u: 1, v: 1})
        step(mid, [u], limit=0)
        while mid.credit[v] == start.credit[v]:
            assert not mid.settled
            step(mid, limit=1, reverse=rev)
        step(mid, [v], reverse=rev)
        opened, _ = S["E"]["shot"](mid, anchor, 1, reverse=rev)
        design = S["P"]["DESIGN"]
        for case in design["CASES"]:
            funds = {int(idx[u]): n for u, n in zip((5, 12, 25, 35, 27), case, strict=True) if n}
            src, _, _ = S["E"]["spend"](opened, funds, rev)
            yield idx, rev, design["FLIGHTS"]["label"](case), src


def compare(copies):
    plain = copies[0][1]
    for idx, bank in copies[1:]:
        LAB["same_books"](plain, bank, idx)
        assert plain.funding_log == {(int(idx[u]), i): n for (u, i), n in bank.funding_log.items()}


def release(copies, u, rev):
    if u is None:
        return {}
    b = copies[0][1]
    cut = b.credit + b.debit
    for idx, bank in copies:
        assert bank.settled
        step(bank, [int(idx[u])], reverse=rev)
        assert bank.settled and bank.funding_log[int(idx[u]), int(cut[u])][-1] == 1
    return S["P"]["suffix"](b, cut)


def fork(copies, grants):
    return [(idx, A["reserve"](b, Counter(int(idx[u]) for u in grants if u is not None)))
            for idx, b in copies]


def capture():
    stored = S["P"]["load"](D["OLD"] / "books.json.gz")["pairs"]
    readings = {False: {}, True: {}}
    peers = [peer_openings(*p) for p in PAIRS]
    for ordinary, *twins in zip(S["sources"](), *peers, strict=True):
        mesh, rev, label, source, _ = ordinary
        copies = [(np.arange(mesh.sink+1), source)]
        for idx, reverse, key, bank in twins:
            assert (reverse, key) == (rev, label)
            copies.append((idx, bank))
        compare(copies)
        trained = fork(copies, [7, 20]*20)
        for i, shot in enumerate(stored[label]["train"]["shots"][:40]):
            assert release(trained, (7, 20)[i%2], rev) == shot["books"]
        compare(trained)
        cases = {}
        for name, n, donor, emit in D["trials"](label):
            base = trained if n else copies
            grants = (donor, 7 if emit else None, 20)
            runs = fork(base, grants)
            b = runs[0][1]
            cuts = {str(u): int(b.credit[u]+b.debit[u]) for u in LOCAL}
            words = [release(runs, u, rev) for u in grants]
            assert not b.remaining
            compare(runs)
            marks = {}
            for (a, v), (idx, twin) in zip(PAIRS, runs[1:], strict=True):
                marks[f"{a}/{v}"] = {str(u): twin.front[i, base[0][1].credit[u]:b.credit[u]].tolist()
                                    for i, u in enumerate((a, v))}
            journals = {str(u): list(b.journal(u)) for u in LOCAL}
            cases[name] = dict(words=words, marks=marks, cuts=cuts, journals=journals)
        readings[rev][label] = cases
        print(label, "reverse", rev, len(cases), "continuations verified", flush=True)
    assert readings[False] == readings[True]
    return json.dumps(readings[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves a new archive.")
    assert (HERE / "forecast.json").is_file()
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
