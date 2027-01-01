"""Send an actual optical catch back through the calibrated A station to W."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys
import gzip
import json
from hashlib import sha256
import numpy as np

HERE = Path(__file__).resolve().parent
REST = run_path(str(HERE.parent / "acquire.py"))
PI = HERE.parents[2]
OPT = run_path(str(PI / "photon/charged_target/converted_pair/opened_x.py"))
LAB = OPT["LAB"]
A, B, M, W, K = (REST[k] for k in ("A", "B", "M", "W", "K"))
X, N = OPT["X"], OPT["N"]
PILOT = 32674325
TGT = 32674305
LEFT, RIGHT = REST["LEFT"], REST["RIGHT"]
PATHS = (LEFT[1:], RIGHT, (M, W, TGT), (K, W), (PILOT, B))
SPARE = {TGT, 32676871, 32674317}


def book(bank):
    return LAB["book"](bank)


def travel(bank, ids, funds):
    q = [ids[u] for u in funds]
    nxt = LAB["reserve"](bank, q)
    LAB["admit"](nxt, q)
    assert nxt.settled and not nxt.stock[nxt.a.sink]
    before = bank.credit + bank.debit
    after = nxt.credit + nxt.debit
    words = {}
    for j in np.flatnonzero(after != before):
        i = int(j)
        u = 2 * bank.a.names[i // 2] + i % 2
        words[u] = nxt.words(i)[int(before[i]) :].tobytes().hex()
    return nxt, words


def mounted(width, sense, source, destination, *, register=None):
    mesh, ids, starts = OPT["DRIVE"]["mount"](width, sense, source, "V-first")
    stock = mesh.stock.copy()
    hand = mesh.hand.copy()
    hand[ids[A]] = LAB["peers"](A).index(destination)
    for path in PATHS:
        for u, v in zip(path, path[1:]):
            hand[ids[u]] = LAB["peers"](u).index(v)
    for u in (*LEFT[1:3], *RIGHT[1:3], K, PILOT):
        stock[ids[u]] = 1
    for u in (*SPARE, B, M, W):
        stock[ids[u]] = 0
    if destination == N:
        stock[ids[N]] = 0
    mesh = replace(mesh, stock=stock, hand=hand)
    original_ids = ids
    if register is not None:
        mesh, ids = register(mesh, ids)
    initial = LAB["SP"]["Settlement"](mesh).advance()
    funded, bits = travel(initial, ids, starts)
    ref, idsref = OPT["flight"](width, sense, source, destination, assay=False)
    assert idsref == original_ids and bits == book(ref)
    assert funded.hand[ids[X]] == 0
    raw = OPT["DRIVE"]["READ"]["path_of"](bits, starts[0])
    assert raw[-3:] == [OPT["B"], A, destination]
    encoded = OPT["EXP"]["RIG"]["serialize"](bits, raw)
    return (
        funded,
        ids,
        dict(
            start=starts[0],
            payments=len(raw) - 1,
            prefix=sha256(bytes.fromhex(encoded)).hexdigest(),
            last=raw[-3:],
            capture={u: bits[u] for u in raw[-3:]},
        ),
    )


def control(catch, ids, kind):
    # Counterfactual pasts are prepared before any admission in that arm.
    stock = catch.stock.copy()
    stock[ids[A]] = int(kind in ("A", "direct"))
    stock[ids[X]] = 0
    base = LAB["SP"]["Settlement"](
        replace(catch.a, stock=stock, hand=catch.hand.copy())
    ).advance()
    assert base.settled and not book(base)
    if kind in ("X", "direct"):
        base, admit = travel(base, ids, [X])
        assert not admit
    return base


def menus(a, x):
    ap = 2 - a
    xp = 2 - x
    return ((ap - 1, xp), (ap, xp - 1), (ap, xp))


def assay(bank, ids, a, x, restore):
    stages = []
    for funds in ([A] * a, [X] * x, [PILOT], [M], [K]):
        bank, words = travel(bank, ids, funds)
        stages.append(words)
    if restore:
        bank, words = travel(bank, ids, [B, M])
        stages.append(words)
    return bank, stages


def capacity(bank):
    # Historical credits and identity records are independent of future work capacity.
    return (bank.stock.tobytes(), bank.hand.tobytes(), int(bank.progress[0]) % 2)


def study(width, sense, source):
    catch, ids, origin = mounted(width, sense, source, X)
    rows = {}
    seen = set()
    first = {}
    for kind, (a, x) in {
        "none": (0, 0),
        "A": (1, 0),
        "X": (0, 1),
        "direct": (1, 1),
        "optical": (1, 1),
    }.items():
        body = catch if kind == "optical" else control(catch, ids, kind)
        assert (body.stock[ids[A]], body.stock[ids[X]]) == (a, x)
        assert np.array_equal(body.hand, catch.hand)
        assert np.sum(body.stock) - a - x == np.sum(catch.stock) - 2
        if kind != "optical":
            assert np.flatnonzero(body.stock != catch.stock).tolist() == sorted(
                ids[u] for u, v in ((A, a), (X, x)) if not v
            )
        tests = {}
        for i, (ap, xp) in enumerate(menus(a, x)):
            end, stages = assay(body, ids, ap, xp, i == 2)
            tests[f"{ap}/{xp}"] = stages
            assert bool(TGT in stages[4]) == (i == 2)
            for words in stages:
                seen.update(words)
            if i == 2:
                if kind == "none":
                    full = capacity(end)
                assert capacity(end) == full
                assert not end.stock[-1]
        rows[kind] = tests
    # A vacant side intake preserves the old diverted capture at N. It changes
    # the laboratory, so its threshold and endpoint enter no rest calibration.
    divert, dids, alternative = mounted(width, sense, source, N)
    probe, stages = assay(divert, dids, 1, 1, False)
    for words in stages:
        seen.update(words)
    for u in sorted(seen | {A, X, B, M, W, K, TGT, PILOT}):
        j = ids[u]
        first[u] = [int(catch.stock[j]), int(catch.hand[j])]

    def priority(bank, ids, u):
        return [
            int(2 * bank.a.names[i // 2] + i % 2)
            for j in bank.a.priority[ids[u]]
            if (i := int(j)) >= 0
        ]

    return dict(
        ref=origin,
        rows=rows,
        first=first,
        roster={u: [LAB["peers"](u), priority(catch, ids, u)] for u in first},
        diverted=dict(
            ref=alternative,
            first={
                u: [int(divert.stock[dids[u]]), int(divert.hand[dids[u]])]
                for u in first
            },
            stages=stages,
        ),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = {}
    for sense in (-1, 1):
        for source in ("flight", "last"):
            d = study(3, sense, source)
            assert d == study(4, sense, source)
            data[f"{sense}/{source}"] = d
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars, two senses, 1940 and last-link captures, work thresholds and common restored capacities verified."
    )
