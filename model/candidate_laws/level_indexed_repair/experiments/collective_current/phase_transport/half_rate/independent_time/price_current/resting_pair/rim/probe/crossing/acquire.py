"""Reproduce the paired ordinary releases, requests and untouched continuations."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "read.py"))
A, F, R, J = (Q[name] for name in ("A", "F", "R", "J"))
U, C, X, H, V, Y, D = J["RING"]
P, S = F["P"], F["S"]
WHO = dict(zip("UCXHVYD", J["RING"], strict=True))
PLANS = (
    "CHHVYYDC",
    "CHVHYYDC",
    "HHVYYD",
    "XXC",
    "DD",
    "DDCXDCD",
    "HHHCXCXU",
    "YDVDY",
    "+D",
)
FILE = HERE / "crossing.json.gz"


def request(bank, nodes, pay, plan, cut):
    fork = deepcopy(bank)
    if plan.startswith("+"):
        fork.stock[nodes[D]] += 1
    tickets = []
    for letter in plan.removeprefix("+"):
        ticket = pay(fork, nodes[WHO[letter]])
        tickets.append(list(map(int, ticket)) if ticket else None)
    edits = {
        w: fork.words(j)[cut[w] :].tobytes().hex()
        for w, j in sorted(nodes.items())
        if len(fork.words(j)) != cut[w]
    }
    return tickets, edits


def acquire():
    src = run_path(str(R["LAB"] / "passive_run.py"))
    base, nodes, ring, shifts, _ = src["prepare"](202, False)
    keys = sorted(nodes)
    slot = 3 + F["layout"]()[0][U][1].index(P)
    rows = []
    for case in (54, 71, 84):
        amounts, doors = src["openings"]()[case]
        hot = src["FULL"]["launch"](
            base,
            nodes,
            ring,
            amounts,
            [(j + k) % 3 for j, k in zip(doors, shifts, strict=True)],
        )
        start = [(int(hot.a.stock[nodes[w]]), int(hot.a.hand[nodes[w]])) for w in keys]
        for site in (62094, 65244):
            stock = hot.a.stock.copy()
            stock[nodes[A["B"]]] += 1
            stock[nodes[site]] += 6
            bank = type(hot)(
                replace(hot.a, sources=[], mask=hot.a.mask * 0, stock=stock)
            )
            while bank.words(nodes[U]).tobytes().count(slot) < 9:
                assert not bank.settled
                bank.advance(limit=1)
            before = [len(bank.words(nodes[w])) for w in keys]
            bank.advance(limit=1)
            cut = {w: len(bank.words(nodes[w])) for w in keys}
            tests = {
                plan: request(bank, nodes, src["LAB"]["PAY"], plan, cut)
                for plan in PLANS
            }
            bank.advance()
            assert bank.settled
            pages = [bank.words(nodes[w]).tobytes().hex() for w in keys]
            rows.append([case, site, start, before, list(cut.values()), pages, tests])
    raw = json.dumps([keys, rows], separators=(",", ":")).encode()
    if sys.argv[1:] == ["--record"]:
        with FILE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    else:
        assert len(sys.argv) == 1 and decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())


def verify_paid():
    """Check the price on the original trap apparatus and match every free book."""
    paid = run_path(str(HERE.parents[2] / "acquire.py"))
    baseline = decompress((HERE.parents[2] / "second.json.gz").read_bytes())
    assert sha256(baseline).hexdigest() == F["CONTROL"]
    originals = {
        k: arms
        for rev, flip, k, _, arms in json.loads(baseline)
        if not rev and not flip
    }
    base, nodes, units, shifts, _ = paid["R"]["prepare"](202, False)
    keys, rows = json.loads(decompress(FILE.read_bytes()))
    for case, site, _, _, _, pages, _ in rows:
        stock = base.a.stock.copy()
        stock[nodes[site]] += 6
        trial = type(base)(replace(base.a, stock=stock))
        readers, arms = paid["experiment"](
            trial, nodes, units, shifts, case, False, False, 1
        )
        assert readers == keys
        assert json.loads(json.dumps([a[:3] for a in arms])) == [
            a[:3] for a in originals[case]
        ]
        assert all(a[5] == b[5] + 6 for a, b in zip(arms, originals[case], strict=True))
        assert arms[3][3] == pages
    print(
        "All six double captures have the same price tests and release pages as their independently generated controls."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks require assertions")
    acquire()
    verify_paid()
