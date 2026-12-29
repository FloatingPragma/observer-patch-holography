"""Repeat ordinary releases and check the next paid door against the frozen books."""

from argparse import ArgumentParser
from gzip import compress, decompress
from importlib import import_module
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent

SOURCE, CENTRE = 2, 0


def take(law, signed_run, stock, reverse, side):
    a = law.prepare(1, stock=stock, reverse_priority=reverse)
    a.hand[SOURCE] = side
    active = [u for u in range(a.sink) if a.active[u]]
    base = law.Settlement(a).advance()
    books = {u: base.words(u).tobytes() for u in active}
    # Enrol the first physical read payment only. Each pre-probe cut is a
    # clearance. No money is available anywhere else before that first issue.
    child = law.reserve(base, [SOURCE])
    law.advance_reserved(child, [SOURCE], limit=0)
    while child.debit[SOURCE] == base.debit[SOURCE]:
        law.advance_reserved(child, limit=1)
    probe = {}
    for u in active:
        post = child.words(u).tobytes()
        assert post.startswith(books[u])
        suffix = post[len(books[u]) :]
        if suffix:
            probe[u] = suffix.hex()
    assert sum(len(bytes.fromhex(x)) for x in probe.values()) == 2
    signed = {}
    if stock == 4 and signed_run is not None:
        # Each initial integer is the *recorded* first payment, after the
        # experiment's conversion from the three named doors to -1, 0, +1.
        opening = {u: (book[0] & 7) - 1 for u, book in books.items() if u % 2 == 0}
        for keep in (True, False):
            bank = law.Settlement(a)
            reports = signed_run(bank, opening, keep=keep)
            assert all(bank.words(u).tobytes() == book for u, book in books.items())
            heard = {}
            for v in a.near[CENTRE].tolist():
                heard[v] = [
                    [j, s, t, str(value)]
                    for (u, w, j), (s, t, value) in sorted(reports.items())
                    if (u, w) == (CENTRE, v)
                ][:4]
                assert len(heard[v]) == 4
            signed["kept" if keep else "overwritten"] = heard
    graph = {u: [a.near[u].tolist(), a.priority[u].tolist()] for u in active}
    return graph, {
        "books": {u: b.hex() for u, b in books.items()},
        "probe": probe,
        "signed": signed,
    }


def acquire(law, signed_run):
    series = []
    for stock, reverse in [(4, False), (4, True), (3, True)]:
        arms = []
        for side in range(3):
            graph, arm = take(law, signed_run, stock, reverse, side)
            arms.append(arm)
        series.append(
            {"stock": stock, "reversePriority": reverse, "graph": graph, "arms": arms}
        )
    return {
        "level": 1,
        "placement": 1,
        "seed": 1477,
        "source": SOURCE,
        "centre": CENTRE,
        "series": series,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, default=HERE.parents[2])
    parser.add_argument(
        "--include-signed",
        action="store_true",
        help="also reproduce the auxiliary signed reports",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="write a new archive instead of checking the frozen one",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    sys.path.insert(0, str(args.candidates))
    law = import_module("level_indexed_repair")
    signed_run = (
        import_module("signed_returns.service").run if args.include_signed else None
    )
    observed = acquire(law, signed_run)
    payload = json.dumps(observed, sort_keys=True, separators=(",", ":")).encode()
    if args.out:
        with args.out.open("xb") as output:
            output.write(compress(payload, compresslevel=9, mtime=0))
    else:
        archive = decompress((HERE / "books.json.gz").read_bytes())
        if args.include_signed:
            assert payload == archive
        else:
            expected = json.loads(archive)
            for panel in expected["series"]:
                for arm in panel["arms"]:
                    arm["signed"] = {}
            assert json.loads(payload) == expected
        print("Reproduced nine ordinary releases and their next payments.")
