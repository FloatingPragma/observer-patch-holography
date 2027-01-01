"""Fresh native trials of a sponsor and a second payer using the reference service."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PANEL = run_path(str(HERE / "panel.py"))
PITCH = HERE.parents[1]
OLD = run_path(str(PITCH / "acquire.py"))
N = OLD["ENGINE"]
READ = OLD["READER"]
OUT = HERE / "records.json.gz"


def reps(priority):
    row = next(
        r
        for r in json.loads(decompress((PITCH / "free.json.gz").read_bytes()))
        if r["level"] == 202
        and r["seed"] == 1486
        and r["priority"] == priority
        and len(r["sites"]) == 7
    )
    ids = row["sites"]
    N["SITES"][202] = ids[:-1]
    a, chosen = N["setup"](202, priority, "long", [ids[-1]], 1486)
    assert (
        ids == chosen
        and row["doors"] == a.near[ids].tolist()
        and row["incoming"] == a.priority[ids].tolist()
        and row["first"] == a.hand[ids].tolist()
    )
    del row["free"]
    return row, a


def run(opening, ids, hand, deposit, seq, reverse):
    stock = opening.stock.copy()
    stock[ids] = 1
    stock[ids[0]] += deposit
    hands = opening.hand.copy()
    hands[ids] = hand
    a = replace(opening, stock=stock, hand=hands, sources=[ids[0]])
    u = ids[4]
    b = N["reserve"](N["Settlement"](a), {u: sum(seq)})
    b.advance(limit=1, reverse=reverse)
    # T and S are both odd. Each lab grant precedes a T service, even if
    # no grant or receipt was recorded by T during its preceding service.
    marks = [j for j, x in enumerate(seq) if x]
    b.advance(limit=2 * marks[0], reverse=reverse)
    for i, j in zip(marks, marks[1:] + [len(seq)], strict=True):
        assert b.progress[0] == 2 * i + 1
        N["advance_reserved"](b, {u: 1}, limit=2 * (j - i), reverse=reverse)
    assert not b.settled and not b.remaining and b.progress[0] == 2 * len(seq) + 1
    assert sum(map(len, b.funding_log.values())) == sum(seq)
    return [b.words(v).tobytes() for v in ids]


def main(record):
    assert PANEL["freeze"]() == (
        844800,
        "bfc1fdd88ce1abf08f52d77a7371ababb8d0719359eca3ac8dc4e17b16ab3824",
    )
    data = []
    for priority in (False, True):
        row, a = reps(priority)
        arms = PANEL["openings"](row, READ)
        print(priority, arms, flush=True)
        for panel, i, q in PANEL["cases"]():
            count, _, deposit = PANEL["SIZES"][panel]
            trials = []
            digest = sha256()
            for j in range(count):
                seq = PANEL["tickets"](panel, i, q, j)
                raw = run(a, row["sites"], arms[i], deposit, seq, False)
                assert raw == run(a, row["sites"], arms[i], deposit, seq, True)
                for book in raw:
                    digest.update(len(book).to_bytes(4, "little") + book)
                trials.append(raw[1].hex())
            data.append(
                dict(
                    panel=panel,
                    priority=priority,
                    opening=i,
                    first=arms[i],
                    q=q,
                    books=trials,
                    digest=digest.hexdigest(),
                )
            )
            print(priority, panel, i, q, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    if record:
        with OUT.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert raw == decompress(OUT.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main(bool(sys.argv[1:]))
