"""Direct four release budgets. Run all requests and turn purchases on fresh copies."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from json import dumps
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "acquire.py"))
LAB = R["LAB"]
FILE = HERE / "direct.json.gz"
A, B = 64784, 65248
ARMS = ((0, 0), (1, 0), (0, 1), (1, 1))
CASES = (54, 71, 84, 1, 12, 3)


def run():
    r = run_path(str(LAB / "passive_run.py"))
    buy = run_path(str(HERE.parents[1] / "portable/acquire.py"))["buy"]
    openings = r["openings"]()
    pay = r["LAB"]["PAY"]
    P = R["P"]
    U = R["U"]
    WHO = R["WHO"]
    rows = []
    for rev in (False, True):
        base, nodes, ring, shifts, _ = r["prepare"](202, rev)
        for flip in (False, True):
            chart = P["layout"](202, flip)[0]
            for i in CASES:
                amounts, doors = openings[i]
                hot = r["FULL"]["launch"](
                    base,
                    nodes,
                    ring,
                    amounts,
                    [(j + k) % 3 for j, k in zip(doors, shifts, strict=True)],
                )
                priority = hot.a.priority[:, ::-1] if flip else hot.a.priority
                assert hot.a.stock[nodes[A]] >= 1
                for a, b in ARMS:
                    stock = hot.a.stock.copy()
                    stock[nodes[A]] += a - 1
                    stock[nodes[B]] += b
                    bank = type(hot)(
                        replace(
                            hot.a,
                            sources=[],
                            mask=hot.a.mask * 0,
                            stock=stock,
                            priority=priority.copy(),
                        )
                    )
                    slot = 3 + chart[U][1].index(R["PAYER"])
                    stops = []
                    for k in (5, 6):
                        while bank.words(nodes[U]).tobytes().count(slot) < k:
                            assert not bank.settled
                            bank.advance(reverse=rev, limit=1)
                        lengths = {v: len(bank.words(nodes[v])) for v in sorted(nodes)}
                        tests = []
                        for plan in R["PLANS"]:
                            copy = deepcopy(bank)
                            jobs = []
                            for letter in plan:
                                ticket = pay(copy, nodes[WHO[letter]])
                                jobs.append(list(map(int, ticket)) if ticket else None)
                            appended = {
                                w: copy.words(nodes[w])[j:].tobytes().hex()
                                for w, j in lengths.items()
                                if len(copy.words(nodes[w])) != j
                            }
                            tests.append([jobs, appended])
                        turn, repeat = buy(bank, nodes, k)
                        stops.append([list(lengths.values()), tests, turn, repeat])
                    bank.advance(reverse=rev)
                    assert bank.settled
                    books = [
                        bank.words(nodes[w]).tobytes().hex() for w in sorted(nodes)
                    ]
                    digest = sha256(
                        dumps(books, separators=(",", ":")).encode()
                    ).hexdigest()
                    rows.append([rev, flip, i, a, b, stops, digest])
                print(rev, flip, i, len(rows), flush=True)
    return dumps([sorted(nodes), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = run()
    if sys.argv[1:] == ["--record"]:
        with FILE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
