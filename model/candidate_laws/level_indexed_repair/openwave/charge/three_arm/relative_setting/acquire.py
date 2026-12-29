"""Send two independently prepared, order-sensitive native originals to one witness."""

from dataclasses import replace
from itertools import permutations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
P, PAY, X = (BASE[k] for k in ("P", "PAY", "X"))
H, C, W, F = 32674402, 32674404, 32674429, 32674412
SOURCE = BASE["DONORS"]
REFERENCE = list(P.chart(H))
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
FIELDS = ("stock", "hand", "sent", "credit", "debit", "mask", "page",
          "offer", "ack", "known", "front", "direct", "progress", "first")


def forward_state(bank):
    # Compare the inputs to future native transitions, apart from the journal
    # bytes that are appended to but never consulted by the payment decision.
    assert not bank.remaining
    return tuple(getattr(bank, field).tobytes() for field in FIELDS)


def opening(width, reverse, bare_reference):
    base, ids, parked, _ = BASE["opening"](width, reverse, False)
    op = base.a
    hand, stock, mask = op.hand.copy(), op.stock.copy(), op.mask.copy()
    assert not set([H, W, F, *REFERENCE]) & set(parked)
    for u in [H, *REFERENCE]:
        stock[ids[u]] = 1
    for u in REFERENCE:
        hand[ids[u]] = P.chart(u).index(H)
    hand[ids[H]] = 0
    hand[ids[C]] = P.chart(C).index(W)
    for j in range(3):
        mask[ids[SOURCE[j]]] = 1 << j
        mask[ids[REFERENCE[j]]] = 7 if bare_reference else 1 << j
    return P.Settlement(replace(op, hand=hand, stock=stock, mask=mask)).advance(), ids


def received(bank, ids, inverse, u):
    i = ids[u]
    pages = []
    for k, a in enumerate(bank.page[i]):
        if a:
            credit, writer = divmod(int(a), 1 << 32)
            pages.append([PAIRS[k], inverse[writer - 1], credit])
    return [int(bank.credit[i]), int(bank.debit[i]), int(bank.mask[i]), pages]


def expose(parent, ids, inverse, donors, order, roster):
    grants = [ids[u] for u in donors]
    child = P.reserve(parent, grants)
    P.advance_reserved(child, grants, limit=0)
    issues = []
    for j in order:
        u = donors[j]
        t = PAY(child, ids[u])
        assert t
        issues.append([int(t[0]), int(t[1]), *t[2:]])
    P.advance_reserved(child)
    assert child.settled
    start = parent.debit + parent.credit
    words = {}
    for i in np.flatnonzero(child.debit + child.credit != start):
        u = inverse[int(i)]
        a = child.words(i)[start[i]:].tobytes()
        words[u] = a.hex()
        outlets = P.chart(u)
        inputs = tuple(inverse[int(v)] for v in child.a.priority[i] if v >= 0)
        assert set(inputs) == {v for v in outlets if not P.drain(v // 2)}
        assert roster.setdefault(u, [outlets, inputs]) == [outlets, inputs]
    local = {u: received(child, ids, inverse, u) for u in (X, H, C, W, F)}
    return child, dict(grants=donors, commands=issues, words=words, local=local)


def acquire(width):
    result = {}
    orders = {''.join(map(str, perm)): perm for perm in permutations(range(3))}
    for reverse in (0, 1):
        roster = {}
        panel, mechanical = {}, {}
        for bare in (0, 1):
            opening_bank, ids = opening(width, reverse, bare)
            inverse = {i: u for u, i in ids.items()}
            common = {}
            source_rows, reference_rows = {}, {}
            for name, seq in orders.items():
                bank, sr = expose(opening_bank, ids, inverse, SOURCE, seq, roster)
                source_rows[name] = sr
                digest = forward_state(bank)
                assert common.setdefault(("source", name[-1]), digest) == digest
                for other, ref_order in orders.items():
                    done, rr = expose(bank, ids, inverse, REFERENCE, ref_order, roster)
                    reference_rows[name + "/" + other] = rr
                    digest = forward_state(done)
                    work = tuple(getattr(done, k).tobytes() for k in
                                 ("stock", "hand", "sent", "credit", "debit", "progress"))
                    assert mechanical.setdefault("all", work) == work
                    key = ("combined", name[-1], other[-1])
                    assert common.setdefault(key, digest) == digest
            panel[str(bare)] = dict(source=source_rows, reference=reference_rows)
        result[str(reverse)] = dict(roster=roster, panel=panel)
    return result


def vacancies(width):
    result = {}
    for reverse in (0, 1):
        roster = {}
        tests = {}
        for bare in (0, 1):
            ready, ids = opening(width, reverse, bare)
            inverse = {i: u for u, i in ids.items()}
            for perm in permutations(range(3)):
                name = "".join(map(str, perm))
                bank, ref = expose(ready, ids, inverse, REFERENCE, perm, roster)
                assert bank.stock[ids[C]] == 1 and bank.credit[ids[W]] == 0
                bids = []
                for n in (0, 1):
                    grants = {ids[C]: n}
                    child = P.reserve(bank, grants)
                    P.advance_reserved(child, grants, limit=0)
                    ticket = PAY(child, ids[C])
                    bids.append(dict(ticket=([int(ticket[0]), int(ticket[1]), *ticket[2:]]
                                             if ticket else None),
                                     witness=received(child, ids, inverse, W)))
                tests[f"{bare}/{name}"] = dict(reference=ref, bids=bids)
        result[str(reverse)] = dict(roster=roster, tests=tests)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for acquire_set, filename in ((acquire, "books.json.gz"), (vacancies, "vacancies.json.gz")):
        d = acquire_set(6)
        assert d == acquire_set(8)
        raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 144 combined, 24 vacant-catcher histories per collar and the matching future states.")
