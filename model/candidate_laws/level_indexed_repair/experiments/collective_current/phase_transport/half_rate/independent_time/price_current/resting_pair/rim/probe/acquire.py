"""Offer the original requests at six local marks on new copies."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[2] / "relative/acquire.py"))
Q = run_path(str(HERE.parent / "read.py"))
U = R["U"]
FILE = HERE / "requests.json.gz"
A, B = 64784, 65248


def appendix(bank, nodes, order, pay, cut):
    fork = deepcopy(bank)
    offers = []
    for letter in order:
        ticket = pay(fork, nodes[R["WHO"][letter]])
        offers.append(list(map(int, ticket)) if ticket else None)
    edits = {
        w: fork.words(j)[cut[w] :].tobytes().hex()
        for w, j in sorted(nodes.items())
        if len(fork.words(j)) != cut[w]
    }
    return offers, edits


def other_histories(source):
    raw = decompress(source.read_bytes())
    for site, (owner, workers, arms) in zip(
        sorted(Q["layout"]()[1]), json.loads(raw), strict=True
    ):
        assert site == owner and len(arms) == 4
        for i, books in enumerate(arms):
            yield site, i, Q["decode"](workers, books)


def acquire(extra):
    src = run_path(str(R["LAB"] / "passive_run.py"))
    base, nodes, ring, shifts, _ = src["prepare"](202, False)
    keys = sorted(nodes)
    amounts, doors = src["openings"]()[54]
    hot = src["FULL"]["launch"](
        base,
        nodes,
        ring,
        amounts,
        [(j + k) % 3 for j, k in zip(doors, shifts, strict=True)],
    )
    pay = src["LAB"]["PAY"]
    chart, _, _ = Q["layout"]()
    slot = 3 + chart[U][1].index(R["PAYER"])
    if extra == 3:
        history = [(None, i, q) for i, q in enumerate(Q["controls"]())]
        history.extend(Q["trials"]())
    else:
        history = other_histories(
            HERE / "nine.json.gz" if extra == 9 else HERE.parent / "relay/six.json.gz"
        )
    inputs = [(int(hot.a.stock[nodes[w]]), int(hot.a.hand[nodes[w]])) for w in keys]
    rows = []
    for site, i, old in history:
        a, b = ((0, 0), (1, 0), (0, 1), (1, 1))[i]
        stock = hot.a.stock.copy()
        stock[nodes[A]] += a - 1
        stock[nodes[B]] += b
        if site is not None:
            stock[nodes[site]] += extra
        bank = type(hot)(replace(hot.a, sources=[], mask=hot.a.mask * 0, stock=stock))
        stops = []
        for k in range(5, 11):
            while bank.words(nodes[U]).tobytes().count(slot) < k:
                assert not bank.settled
                bank.advance(limit=1)
            cut = {w: len(bank.words(nodes[w])) for w in keys}
            assert all(bank.words(nodes[w]).tobytes() == old[w][: cut[w]] for w in keys)
            for w, (start, d) in zip(keys, inputs, strict=True):
                delta = (a - 1) * (w == A) + b * (w == B) + extra * (w == site)
                out = sum(x < 3 for x in old[w][: cut[w]])
                assert (bank.stock[nodes[w]], bank.hand[nodes[w]]) == (
                    start + delta + cut[w] - 2 * out,
                    (d + out) % 3,
                )
            tests = [appendix(bank, nodes, plan, pay, cut) for plan in R["PLANS"]]
            stops.append([list(cut.values()), tests])
        bank.advance()
        assert bank.settled and all(
            bank.words(nodes[w]).tobytes() == old[w] for w in keys
        )
        rows.append([site, i, stops])
        if i == 3:
            print(site, len(rows), flush=True)
    return json.dumps([keys, inputs, rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "panel", choices=["three", "six", "nine"], nargs="?", default="three"
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")

    def verify(file, raw):
        if args.record:
            with file.open("xb") as stream:
                stream.write(compress(raw, mtime=0))
        assert decompress(file.read_bytes()) == raw
        print(file.name, sha256(raw).hexdigest(), flush=True)

    if args.panel == "nine":
        maker = run_path(str(HERE.parent / "relay/acquire.py"))
        verify(HERE / "nine.json.gz", maker["acquire"](9))
    if args.panel != "three":
        FILE = HERE / (args.panel + "_tests.json.gz")
    verify(FILE, acquire({"three": 3, "six": 6, "nine": 9}[args.panel]))
