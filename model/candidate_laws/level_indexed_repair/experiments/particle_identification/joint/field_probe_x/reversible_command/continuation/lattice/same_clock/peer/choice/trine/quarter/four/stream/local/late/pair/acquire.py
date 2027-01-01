"""Two three-unit readings, a third control and a continuing experiment."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "again" / "turns.py"))
L = T["L"]
OP = run_path(str(HERE.parents[1] / "acquire.py"))
reserve, advance = OP["reserve"], OP["advance_reserved"]
SITES = ((19, 19), (19, 29), (19, 23), (23, 14))
QUESTIONS = (((0, 1), (1, 2)), ((0, 3),), ((0, 2), (4, 1)))
MORE = (((0, 1), (1, 1), (4, 1)), ((0, 1),), ((0, 2),)) + tuple(
    ((0, 1), (j, 1)) for j in range(1, 6)
)
ARCHIVE = HERE / "books.json.gz"
FOLLOW = HERE / "follow.json.gz"


def acquire(row, reverse):
    ids, a = OP["setup"](202, row["reverse"], 1478)
    assert a.bea == 5 and not any(a.mask)
    parent, dates = OP["release"](a, ids, OP["PULSES"]["A"], reverse)
    assert dates == row["at"] and ids == row["ids"]
    assert [parent.words(u).tobytes().hex() for u in ids] == row["words"]
    # Use the three-unit return certificate for these questions.
    order = [ids[u] for u in T["schedule"](row, cost=3)]

    def pos(bank):
        return (bank.credit[ids] + bank.debit[ids]).tolist()

    def words(bank, start):
        assert bank.settled
        return [
            bank.words(u)[n:].tobytes().hex() for u, n in zip(ids, start, strict=True)
        ]

    def signature(bank):
        assert not any(bank.ack) and not any(bank.mask)
        return dict(
            credit=int(bank.credit[0]),
            known=bank.known[0].tolist(),
            direct=bank.direct.tolist(),
            first=bank.first.tolist(),
            marks=sha256(
                bank.front[0, : bank.credit[0]].astype("<i8").tobytes()
            ).hexdigest(),
        )

    def ask(bank, q):
        at = pos(bank)
        n = int(bank.credit[0])
        for stop, size in (QUESTIONS + MORE)[q]:
            while pos(bank)[0] - at[0] < stop:
                bank.advance(limit=1, reverse=reverse)
                if bank.settled:
                    raise ValueError("Unreachable funding cut")
            assert pos(bank)[0] - at[0] == stop
            advance(bank, {0: size}, limit=0)
        bank.advance(reverse=reverse)
        return dict(
            words=words(bank, at),
            report=signature(bank),
            marks=bank.front[0, n : bank.credit[0]].tolist(),
        )

    result = []
    for pair in SITES:
        start = reserve(parent, pair)
        advance(start, pair, reverse=reverse)
        prep = words(start, pos(parent))
        assert not prep[0] and signature(start) == signature(parent)
        separate = [ask(reserve(start, {0: 3}), q) for q in range(3)]
        follow = [
            ask(reserve(start, {0: sum(v for _, v in plan)}), q)
            for q, plan in enumerate(MORE, 3)
        ]
        funding = Counter(order)
        funding[0] += 6
        bank = reserve(start, funding)
        first = ask(bank, 0)
        assert first == separate[0]
        turns = []
        for u in order:
            at = pos(bank)
            advance(bank, {u: 1}, reverse=reverse)
            turns.append(words(bank, at))
        second = ask(bank, 1)
        assert not bank.remaining
        result.append(
            dict(
                sites=pair,
                prep=prep,
                start=signature(start),
                separate=separate,
                follow=follow,
                turns=turns,
                second=second,
            )
        )
        print(
            row["reverse"],
            pair,
            follow[0]["words"][0],
            flush=True,
        )
    for q in range(len(QUESTIONS + MORE)):
        classes = {}
        for label, b in enumerate(result):
            trial = (b["separate"] + b["follow"])[q]
            record = (trial["words"][0], json.dumps(trial["report"], sort_keys=True))
            classes.setdefault(record, []).append(label)
        print("full", q, list(classes.values()))
    return result


def main():
    rows = [
        r for r in json.loads(decompress(L["PATH"].read_bytes())) if r["key"] == "A"
    ]
    out = []
    for row in rows:
        test = acquire(row, False)
        assert test == acquire(row, True)
        out.append(test)
    new = [[b.pop("follow") for b in tests] for tests in out]
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    assert raw == decompress(ARCHIVE.read_bytes())
    raw = json.dumps(new, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FOLLOW.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(FOLLOW.read_bytes())
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
