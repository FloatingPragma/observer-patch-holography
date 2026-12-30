"""A new fourth report, a one-bit restriction, a fixed circuit and free service."""

import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_recall import (  # noqa: E402
    ask,
    deliver,
    forward,
    funding,
    load,
    read_30,
    rig,
    source,
    transmit,
)


def circuit(x, y, a, b, p):
    return p ^ (x & (1 - b)) ^ (y & (a | b))


def one_bit(retained, p):
    return retained ^ p


def run():
    old = load(HERE.parent / "books.json.gz")
    held = load(HERE.parents[1] / "books.json.gz")["modes"]["location"]["runs"]
    cold = rig.Settlement(
        rig.prepare(202, seed=1502, stock=4, reverse_priority=True)
    ).advance()
    ledger, trials, reference = {}, {}, {}
    for m in ("9", "11", "13", "15"):
        start = source(cold, int(m), held[m], old[m])
        reports = transmit(start, old[m]["trials"]["true"])
        x, y = (read_30(reports, i, 4) for i in (1, 2))
        retained = x | y
        runs = trials[m] = {}
        for task, polarity in product(range(3), range(2)):
            posed = ask(reports, task, polarity)
            cut = rig.checkpoint(posed)
            row = runs[str(2 * task + polarity)] = dict(
                ask=rig.since(posed, rig.checkpoint(reports)), arms={}
            )
            signature = forward(posed)
            assert reference.setdefault("before", signature) == signature
            # No policy chooses the order of the final payments here.
            natural = rig.settle(posed, {30: 3, 76: 3})
            free = rig.since(natural, cut)
            assert free == reference.setdefault("free", free)
            assert funding(natural) == ledger.setdefault(m, funding(natural))
            a, b, p = (read_30(posed, i) for i in (4, 5, 6))
            for name, action in (
                ("last", p),
                ("one", one_bit(retained, p)),
                ("circuit", circuit(x, y, a, b, p)),
            ):
                end = deliver(posed, action)
                assert funding(end) == ledger[m]
                assert int(end.stock.sum() - start.stock.sum()) == 153
                signature = forward(end)
                assert signature == reference.setdefault("after", signature)
                row["arms"][name] = rig.since(end, cut)
                before = rig.checkpoint(end)
                end.advance()
                assert end.settled
                tail = rig.since(end, before)
                assert tail == reference.setdefault("tail", tail)
                for field in ("stock", "sent", "credit", "debit", "hand"):
                    assert (getattr(end, field) == getattr(natural, field)).all()
    return dict(
        trials=trials, funding=ledger, tail=reference["tail"], free=reference["free"]
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Require assertions. --record creates a missing archive.")
    path = HERE / "held.json.gz"
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("72 mounted and 24 free responses agree with the archive.")
