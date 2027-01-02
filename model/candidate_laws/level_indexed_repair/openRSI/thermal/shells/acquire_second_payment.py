"""Record the triggered comparison in SECOND_PAYMENT_PLAN.md."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "crossing_return.py"))
L, R = X["L"], X["R"]
FORECAST = "bb0cb295bb41afd8f7da49ab24cfa8294b1b5d446a2671090c9b9d0309a2a25d"
FILE = HERE / "second_payment.json.gz"
SPLIT = (3432, 3249, 1)
# Receiver, payer, extra units at that receipt. 0 and 1 omit grants.
CASES = {
    4: [SPLIT, (3249, 3432, 2)],
    6: [SPLIT, (3249, 3432, 1), (3070, 3249, 1)],
    8: [SPLIT, (3070, 3249, 2)],
    10: [SPLIT, (3070, 3249, 1), (2899, 3070, 1)],
    12: [SPLIT, (3070, 3249, 1), (2730, 2899, 1)],
    0: [],
    1: [SPLIT],
    -1: [SPLIT, (3070, 3249, 1), (2897, 3070, 1)],
}


def baseline():
    assert (
        sha256((HERE / "SECOND_PAYMENT_PLAN.md").read_bytes()).hexdigest() == FORECAST
    )
    raw = decompress(R["CROSS_FILE"].read_bytes())
    assert sha256(raw).hexdigest() == X["DIGEST"]
    return json.loads(raw)


def panel(pre, donors, held):
    [blank] = [
        trial[1] for j, arm, seq, trial in held if j == 2 and not arm and pre == seq
    ]
    rows = [(None, [], blank)]
    rows.extend(
        (h, step, trial[1])
        for h, step, trial in donors
        if 3251 in L["unpack"](trial[1])
    )
    assert len(rows) == 136
    return rows


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, _, loads, menu, saved = R["A"]["load"]()
    records = []
    for (rev, trials), (key, (pre, donors, held)) in zip(
        saved, baseline(), strict=True
    ):
        assert key == rev
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert (
            op.sink == sink
            and op.bea == 5
            and all(
                list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
            )
        )
        stock = op.stock.copy()
        stock[sorted(loads)] = 0
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        for back in (False, True):
            parent = Settlement(replace(op, stock=stock)).advance(reverse=back)
            b = reserve(parent, menu["low"])
            advance_reserved(b, menu["low"], reverse=back)
            low = R["A"]["words"](trials, "low", False)
            assert b.settled and all(
                b.words(u).tobytes() == low.get(u, b"") for u in links
            )

            def suffix(t, start):
                return [
                    [int(u), t.words(int(u))[start[u] :].tobytes().hex()]
                    for u in np.flatnonzero(t.credit + t.debit > start)
                ]

            def clear(t, g, expected):
                start = t.credit + t.debit
                advance_reserved(t, g, reverse=back)
                assert t.settled and suffix(t, start) == expected

            base = reserve(b, Counter(u for group in R["common"]() for u in group))
            for g, expected in zip(R["common"](), pre, strict=True):
                clear(base, g, expected)
            assert not base.remaining
            rows = []
            for donor, step, untreated in panel(pre, donors, held):
                source = base
                if donor is not None:
                    source = reserve(base, [donor])
                    clear(source, [donor], step)
                start = source.credit + source.debit
                for case, program in CASES.items():
                    grants = [2893] + [u for u, v, n in program for _ in range(n)]
                    t = reserve(source, grants)
                    advance_reserved(t, [2893], limit=0, reverse=back)
                    pending = program.copy()
                    cuts = []
                    while pending:
                        assert not t.settled
                        advance_reserved(t, limit=1, reverse=back)
                        for u, v, n in pending.copy():
                            # Only this station's own new book can trigger a purchase.
                            local = t.words(u)[start[u] :].tobytes()
                            if any(w % 8 == 3 + slots[u].index(v) for w in local):
                                advance_reserved(t, [u] * n, limit=0, reverse=back)
                                assert t.funding_log[u, int(start[u]) + len(local)] == (
                                    n,
                                )
                                cuts.append([u, len(local), n])
                                pending.remove((u, v, n))
                    advance_reserved(t, reverse=back)
                    assert t.settled and not t.remaining
                    posts = suffix(t, start)
                    if not case:
                        assert posts == untreated
                    rows.append([donor, case, cuts, posts])
            print(rev, back, len(rows), flush=True)
            if back:
                assert records[-1] == [rev, rows]
            else:
                records.append([rev, rows])
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only writes an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
