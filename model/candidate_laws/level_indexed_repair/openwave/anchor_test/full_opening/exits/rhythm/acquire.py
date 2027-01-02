"""Timed admission by a local receipt. Native comparison, both traversal orders."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LIB = run_path(str(HERE.parents[1] / "acquire.py"))
PLAN = "d7dc7b5831e0727f8601438d48301e3d72849b76777d7c812a61b3ef87dcd8bd"
PAIRS = {1744: (34, 37), 519: (33, 34)}


def cases(seed):
    for n, k, prep in product(
        (16, 23, 41) if seed == 1744 else (23,),
        (1, 2, 3),
        ("", "A", "B", "AB", "BA", "AA", "BB"),
    ):
        yield n, k, prep, [0, 0]
    if seed == 1744:
        for x, y in product((0, 7, 19, 43), repeat=2):
            if x or y:
                yield 41, 2, "", [x, y]


def cut(bank):
    return (bank.debit[:38] + bank.credit[:38]).tolist()


def since(bank, start):
    return {
        str(v): bank.words(v)[u:].tobytes().hex()
        for v, u in enumerate(start)
        if u < bank.credit[v] + bank.debit[v]
    }


def trial(lab, seed, job, rev):
    n, k, prep, delay = job
    pair = PAIRS[seed]
    program = [pair["AB".index(a)] for a in prep]
    due = {v: t for v, t in zip(pair, delay, strict=True) if t}
    bank = LIB["reserve"](lab, program + list(due) + [0, 1] * (6 * n) + [26])
    due[0] = k

    def pay(batch=(), limit=-1):
        LIB["advance_reserved"](bank, batch, limit=limit, reverse=rev)
        if limit < 0:
            assert bank.settled and all(bank.stock[:38] == 1)

    def one(v):
        start = cut(bank)
        pay([v])
        return since(bank, start)

    setup = [one(v) for v in program]
    journal = cut(bank)
    credits = bank.credit[:38].copy()
    triggers = {}
    pay({1: 6 * n}, 0)
    while due and not bank.settled:
        pay(limit=1)
        batch = {}
        for v, t in list(due.items()):
            got = int(bank.credit[v] - credits[v])
            if got >= t:
                del due[v]
                b = cut(bank)
                triggers[str(v)] = [
                    got,
                    b[v] - journal[v],
                    b[32] - journal[32],
                    b[33] - journal[33],
                ]
                batch[v] = 6 * n if v == 0 else 1
        if batch:
            pay(batch, 0)
    if due:
        return {"stalled": [setup, triggers, since(bank, journal)]}
    pay()
    pages = since(bank, journal)
    probe = one(26)
    assert not bank.remaining
    return [setup, triggers, pages, probe]


def capture():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    rows = []
    for seed, flip in product(PAIRS, (False, True)):
        parent = LIB["Settlement"](
            LIB["prepare"](0, placement=1, seed=seed, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for job in cases(seed):
            tests = []
            for rev in (False, True):
                try:
                    tests.append(trial(parent, seed, job, rev))
                except Exception as e:
                    tests.append({"failure": str(e)})
            a, b = tests
            panel.append([job, a if a == b else {"orders": tests}])
        rows.append([seed, flip, since(parent, [0] * 38), panel])
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    data = capture()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(data, compresslevel=6, mtime=0))
    assert data == decompress(out.read_bytes())
    print(sha256(data).hexdigest(), len(data))
    assert not any(b in data for b in (b"orders", b"failure", b"stalled"))
