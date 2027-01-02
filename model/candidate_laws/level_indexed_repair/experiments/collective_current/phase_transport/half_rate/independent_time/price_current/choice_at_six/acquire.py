"""Delay the two mounted choices by one payment from P."""

from copy import deepcopy
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
Q = run_path(str(LAB / "choice_price.py"))
E, F, C = Q["E"], Q["F"], Q["C"]
U, P, S, A = E["U"], E["PAY"], E["S"], E["CMP"]
FILE = HERE / "six.json.gz"


def quiet():
    panel = E["P"]
    chart = E["panel"](202, 0)[0]
    selected = []
    for i, books in enumerate(panel["trials"](panel["load"]()["202/0/0"])):
        bits = []
        for incoming, group in groupby(
            books[U].translate(panel["STRIP"]), lambda a: a >= 3
        ):
            if incoming:
                payers = [chart[U][1][a - 3] for a in group]
                if P in payers or S in payers:
                    bits.append(int(A in payers))
                    if len(bits) == 12:
                        break
        if bits[8:] == [1, 0, 1, 0]:
            selected.append(i)
    assert len(selected) == 37 and set(Q["CASES"]) <= set(selected)
    return tuple(selected)


def choices(release, local, peers, rev, pay, nodes):
    chart = E["panel"](202, 0)[0]

    def protocol(name):
        order = (U, S, A) if name == "Y" else (U, A)
        members = list(
            dict.fromkeys([*order, *(w for q in order for w in chart[q][0])])
        )
        bank = deepcopy(release)
        assert not any(len(bank.words(nodes[k])) for k in members)

        def books():
            return [bank.words(nodes[k]).tobytes().hex() for k in members]

        def until(n, who):
            door = C["arrivals"](chart, who, U)
            while bank.words(local).tobytes().count(door) < n:
                assert not bank.settled
                bank.advance(limit=1, reverse=rev)

        appointments = (
            ((6, P, A), (7, P, S))
            if name == "Y"
            else ((6, P, A), (6, S, A), (7, P, A), (7, S, A))
        )
        cuts = []
        for n, who, buyer in appointments:
            until(n, who)
            sizes = [len(bank.words(nodes[k])) for k in members]
            jobs = []
            for actor in (buyer, U) if name == "reverse" else (U, buyer):
                ticket = pay(bank, nodes[actor])
                jobs.append(None if ticket is None else list(map(int, ticket)))
            cuts.append([sizes, jobs])
        early = books()
        until(10, S)
        return [cuts, early, books()]

    return [protocol(name) for name in ("X", "Y", "reverse")]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions, optionally --record")
    data = E["acquire"](True, tester=choices, choices=quiet())
    if sys.argv[1:] == ["--record"]:
        with FILE.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(FILE.read_bytes()) == data
    print(sha256(data).hexdigest())
