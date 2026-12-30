"""Intervene at identified bilateral receipts in an otherwise ordinary opening."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE / "opening.py"))
L = GEOMETRY["L"]
SET = L["BASE"]["Settlement"]
w = L["load"](L["OLD"])["202"]["lastWalk"]
RING = tuple(int(t[0]) for t in w[10:16])


def run(radius):
    op = GEOMETRY["opening"](radius)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(op.names) for lane in (0, 1)
    }
    named = {i: str(h) for h, i in ids.items()}
    slots = [ids[h] for h in RING]
    chart = {
        str(h): [[named.get(int(x)) for x in arr[i]] for arr in (op.near, op.priority)]
        for h, i in zip(RING, slots)
    }
    b = SET(op)
    cases = {}
    for date in [1206] if radius == 50 else [1467, 1494]:
        anchor = slots[0]
        while b.credit[anchor] < date:
            b.advance(limit=max(1, (date - int(b.credit[anchor]) - 1) // 3))
        assert b.credit[anchor] == date
        begin = {str(h): b.words(i).tobytes().hex() for h, i in zip(RING, slots)}
        captured = []
        for j, (u, v) in enumerate(zip(slots, slots[1:] + slots[:1])):
            door = list(op.near[u]).index(v)
            inc = list(op.priority[v]).index(u) + 3
            for _ in range(24):
                u0 = int(b.debit[u] + b.credit[u])
                v0 = int(b.debit[v] + b.credit[v])
                b.advance(limit=1)
                out = list(map(int, b.words(u)[u0:]))
                received = list(map(int, b.words(v)[v0:]))
                if any(t % 8 == door for t in out):
                    target = next(t for t in out if t % 8 == door)
                    assert 8 * (target // 8) + inc in received
                    break
            else:
                raise AssertionError(("missed natural ticket", date, j))
            if j == 0:
                assert b.credit[anchor] == date
            if j == 5:
                break
            prefix = {str(h): b.words(i).tobytes().hex() for h, i in zip(RING, slots)}
            captured.append(
                (
                    j,
                    b.stock.copy(),
                    b.hand.copy(),
                    b.mask.copy(),
                    int(b.progress[0]) % 2,
                    prefix,
                )
            )
        assert b.credit[anchor] == date + 1
        print(radius, date, "all six gates", flush=True)
        cases[str(date)] = (begin, captured)
    b.advance()
    baseline = {str(h): b.words(i).tobytes().hex() for h, i in zip(RING, slots)}
    del b
    result = {}
    for date, (begin, saved) in cases.items():
        gates = []
        for j, stock, hand, mask, phase, prefix in saved:
            at = slots[j + 1]

            def branch(hold, replace_unit):
                funds = stock.copy()
                if hold:
                    assert funds[at] > 0
                    funds[at] -= 1
                    funds[op.sink] += 1
                if replace_unit:
                    funds[op.sink] -= 1
                    funds[at] += 1
                fork = SET(replace(op, stock=funds, hand=hand, mask=mask))
                fork.progress[0] = phase
                fork.advance()
                return {
                    str(h): fork.words(i).tobytes().hex() for h, i in zip(RING, slots)
                }

            plain = branch(False, False)
            assert all(prefix[h] + plain[h] == raw for h, raw in baseline.items())
            held = branch(True, False)
            restored = branch(True, True)
            assert restored == plain
            gates.append(
                dict(
                    hop=j + 1,
                    lengths={h: len(p) // 2 for h, p in prefix.items()},
                    held=held,
                    replaced=restored,
                )
            )
            print(radius, date, "challenged relay", j + 1, flush=True)
        result[date] = dict(
            start={h: len(p) // 2 for h, p in begin.items()}, gates=gates
        )
    return dict(
        radius=radius,
        ring=[str(h) for h in RING],
        charts=chart,
        baseline=baseline,
        events=result,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for radius in (50, 150):
        record = run(radius)
        raw = json.dumps(record, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"radius{radius}.json.gz"
        if sys.argv[1:] and not path.exists():
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
