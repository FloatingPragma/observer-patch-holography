"""Acquire new continuing releases. All turns and earlier records are kept."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turns.py"))
OLD = T["L"]
OP = run_path(str(HERE.parents[1] / "acquire.py"))
reserve, advance = OP["reserve"], OP["advance_reserved"]
ARCHIVE = HERE / "records.json.gz"


def report(bank):
    assert not any(bank.mask) and not any(bank.ack)
    return dict(
        credit=[int(bank.credit[u]) for u in (0, 5)],
        direct=bank.direct.tolist(),
        first=bank.first.tolist(),
        known=bank.known[0].tolist(),
    )


def acquire(row, reverse):
    key = row["key"]
    ids, a = OP["setup"](202, row["reverse"], 1478)
    assert ids == row["ids"] and a.bea == 5
    parent, dates = OP["release"](a, ids, OP["PULSES"][key], reverse)
    assert dates == row["at"]
    assert [parent.words(u).tobytes().hex() for u in ids] == row["words"]

    def pos(bank):
        return (bank.credit[ids] + bank.debit[ids]).tolist()

    def suffix(bank, at):
        return [bank.words(u)[j:].tobytes().hex() for u, j in zip(ids, at, strict=True)]

    def section(bank, plan):
        # Grant order is (observer, previous local entry relative to this section, amount).
        at = pos(bank)
        n = int(bank.credit[0])
        for u, end, amount in plan:
            while int(bank.credit[u] + bank.debit[u]) - at[ids.index(u)] < end:
                bank.advance(limit=1, reverse=reverse)
                if bank.settled:
                    raise ValueError("Requested stop unreachable")
            assert int(bank.credit[u] + bank.debit[u]) - at[ids.index(u)] == end
            advance(bank, {u: amount}, limit=0)
        bank.advance(reverse=reverse)
        assert bank.settled
        return dict(
            words=suffix(bank, at),
            marks=bank.front[0, n : bank.credit[0]].tolist(),
            report=report(bank),
        )

    def give(bank, u, n, expected):
        new = reserve(bank, {u: n})
        assert section(new, [(u, 0, n)])["words"] == expected
        return new

    warm = give(parent, 0, OLD["WARM"][key], row["warm"])
    splits = OLD["SPLITS"][key]

    def ask(q):
        x, y, cut = splits[q]
        return [(0, 0, x), (0, cut, y)]

    def series(base, start, control=False):
        # A single reservation for the entire experiment, no subsequent copies.
        stations = [ids[i] for i in T["schedule"](row, control)]
        turns = (start, 1 - start) if control else (start, 1 - start, start)
        grants = Counter(stations * (len(turns) - 1))
        grants[0] += sum(splits[start][:2]) * len(turns)
        bank = reserve(base, grants)
        results = []
        for index, q in enumerate(turns):
            extra = []
            if index:
                for station in stations:
                    extra.append(section(bank, [(station, 0, 1)])["words"])
            results.append(
                dict(turns=extra, begin=report(bank), reply=section(bank, ask(q)))
            )
        assert not bank.remaining
        return results

    def follow(base, amounts):
        cost = sum(splits[0][:2])
        bank = reserve(base, {0: cost + sum(amounts)})
        n = 7 if cost == 3 else 20
        # The split control uses one unit on entry seven, one after entry eight.
        return section(bank, ask(0) + [(0, n + i, b) for i, b in enumerate(amounts)])

    rows = []
    for c in row["choices"]:
        base = give(warm, c["site"], 1, c["words"])
        assert sha256(base.words(0).tobytes()).hexdigest() == row["before"]["word"]
        variants = [[4], [3]] if key == "A" else [[3], [1], [2], [1, 1]]
        rows.append(
            dict(
                begin=report(base),
                joint=[series(base, q) for q in (0, 1)],
                control=series(base, 0, True),
                follow=[follow(base, v) for v in variants],
            )
        )
    return rows


def native():
    rows = json.loads(decompress(OLD["PATH"].read_bytes()))
    output = []
    for row in rows:
        trials = acquire(row, False)
        assert trials == acquire(row, True)
        print(
            row["key"],
            row["reverse"],
            [
                dict(
                    credit=c["begin"]["credit"],
                    expected=c["joint"][0][1]["begin"]["direct"][:4],
                    moved=c["control"][1]["begin"]["direct"][:4],
                    follow=c["follow"][0]["words"][0],
                )
                for c in trials
            ],
            flush=True,
        )
        output.append(trials)
    return json.dumps(output, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    raw = native()
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest())
