"""Repeat donor substitution at a local return in the same Level 202 preparation."""

from collections import Counter
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import sys
import json
import gzip

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "check.py"))
TURNS, LEFT, RIGHT = C["script"]("same")
RIM = 16
DEPTH = 4


def capture(width, reverse):
    import numpy as np

    lab = run_path(str(C["HERE"].parent / "acquire.py"))["SHELL"]
    rig = lab["prepare"](width)
    from continuation import advance_reserved, reserve

    loc = rig["loc"]
    mesh = rig["mesh"]
    donor = loc(2)
    guide = loc(RIM)

    def pulse(b, grants, limit=-1):
        new = reserve(b, grants)
        advance_reserved(new, grants, limit=limit, reverse=reverse)
        return new

    def name(i):
        return int(2 * mesh.names[i // 2] + i % 2)

    roster = {}

    def books(a, b):
        old = a.debit + a.credit
        new = b.debit + b.credit
        out = {}
        for q in np.flatnonzero(old != new):
            i = int(q)
            if i == mesh.sink:
                continue
            k = str(name(i))
            if k not in roster:
                roster[k] = {
                    "doors": list(lab["RIG"]["chart"](int(k))),
                    "incoming": [name(int(w)) for w in mesh.priority[i] if w >= 0],
                }
            out[k] = b.words(i)[int(old[i]) : int(new[i])].tobytes().hex()
        return out

    def charge(b):
        return [int(b.credit[donor]), int(b.debit[donor]), bool(b.settled)]

    def return_hand(start):
        b = start
        pulses = []
        while int(b.debit[donor]) % 3:
            a = b
            prev = int(b.debit[donor])
            b = pulse(b, [guide], 0)
            while not b.settled:
                b.advance(limit=1, reverse=reverse)
                if b.debit[donor] > prev and b.debit[donor] % 3 == 0:
                    break
            pulses.append(books(a, b))
        assert b.stock[donor] == 1 and b.credit[donor] % 3 == 0 and b.hand[donor] == 0
        return b, pulses

    bank, _ = rig["source_bank"]([])
    assert not bank.debit.any() and not bank.credit.any()
    states = {"": bank}
    rows = {}
    steps = []
    catalog = {}
    uses = {}
    openings = {}
    loss = []
    for k in range(DEPTH):
        next_states = {}
        representative = None
        for prefix, entry in states.items():
            b, lead = return_hand(entry)
            if len(steps) == k:
                steps.append(lead)
            assert lead == steps[k]
            for letter in "FG":
                key = prefix + letter
                a = pulse(b, [donor] * 3) if letter == "F" else b
                order = LEFT if letter == "F" else RIGHT
                end = pulse(a, [loc(i) for i in sorted(order.elements())])
                assert end.settled
                if representative is None:
                    representative = end
                    loss.append(int(end.stock[mesh.sink]))
                assert np.array_equal(
                    end.stock, representative.stock
                ) and np.array_equal(end.hand, representative.hand)
                rows[key] = [
                    charge(b),
                    charge(end),
                    int(end.debit.sum()),
                    int(end.credit.sum()),
                ]
                if width != 18:
                    pages = [books(b, a), books(a, end)]
                    first = next((i for i, p in catalog.items() if p == pages), key)
                    catalog[first] = pages
                    uses[key] = first
                next_states[key] = end
        states = next_states
    if width == 18:
        return {"loss": loss, "rows": rows}
    for h in roster:
        i = loc(int(h))
        openings[h] = [int(bank.stock[i]), int(bank.hand[i])]
    return dict(
        loss=loss,
        rows=rows,
        roster=roster,
        catalog=catalog,
        steps=steps,
        uses=uses,
        opening=openings,
    )


def acquire():
    out = {}
    for w in (18, 24, 28):
        key = "control" if w == 18 else "main"
        for reverse in (False, True):
            data = capture(w, reverse)
            if key in out and data != out[key]:
                raise AssertionError(
                    (w, reverse, [k for k in data if data[k] != out[key][k]])
                )
            out[key] = data
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


DIGEST = "96d9cd8c9ef72df824dbaaf43d3bc433bb4bc999b742ac97b4e4499b4729ade0"


def check():
    raw = gzip.decompress((HERE / "repeat.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    data = json.loads(raw)
    main, control = data["main"], data["control"]
    assert control["loss"] == [0, 0, 0, 14] and main["loss"] == [0] * 4
    assert RIM in C["RIM"] and LEFT.total() == 197 and RIGHT.total() == 200
    assert len(main["catalog"]) == 8 and len(main["uses"]) == 30
    assert (
        len(main["roster"]) == 858 and main["roster"].keys() == main["opening"].keys()
    )
    original = gzip.decompress((C["HERE"] / "books.json.gz").read_bytes())
    assert sha256(original).hexdigest() == C["DIGEST"]
    prior = json.loads(original)["14"]["cases"]
    assert main["catalog"]["F"] == [
        C["PANEL"]["cases"]["paid"]["formation"],
        prior["same/paid"][0],
    ]
    assert main["catalog"]["G"] == [{}, prior["same/blank"][0]]
    assert main["opening"]["2"] == [1, 0]
    path = [16, 23, 18, 29, 4, 7, 2]
    for u, v in zip(path, path[1:]):
        assert v in main["roster"][str(u)]["doors"]
    assert set(C["PATCH"]) | set(LEFT) | set(RIGHT) <= set(map(int, main["opening"]))
    assert list(map(len, main["steps"])) == [0, 8, 2, 0]
    # Track each local holding, next door, lifetime credits and lifetime issues.
    state = {int(k): (*opening, 0, 0) for k, opening in main["opening"].items()}

    def read(start, pages, grants):
        C["P"]["ledger"](pages, main["roster"])
        result = {}
        for h, (cash, door, credit, debit) in start.items():
            cash += grants[h]
            for slot in bytes.fromhex(pages.get(str(h), "")):
                if slot >= 3:
                    assert slot < 6
                    cash += 1
                    credit += 1
                else:
                    assert cash >= 2 and door == slot
                    door = (door + 1) % 3
                    cash -= 1
                    debit += 1
            result[h] = (cash, door, credit, debit)
        return result

    def ready(s):
        return all(t[0] <= 1 for t in s.values())

    # At each depth the distinct continuations depend only on this letter.
    assert main["uses"].keys() == main["rows"].keys() == control["rows"].keys()
    for key, record in main["uses"].items():
        assert record == "F" * (len(key) - 1) + key[-1]
        assert 1 <= len(key) <= DEPTH and set(key) <= {"F", "G"}

    for k, steps in enumerate(main["steps"]):
        for i, step in enumerate(steps):
            assert ready(state) and state[2][3] % 3
            state = read(state, step, Counter({RIM: 1}))
            if i == len(steps) - 1:
                assert step["2"] == "0302"
            else:
                assert ready(state) and state[2][3] % 3
        price, hand, c, d = state[2]
        assert (price, hand, c % 3, d % 3) == (1, 0, 0, 0) and ready(state) == (
            k in (0, 3)
        )
        mid, pay = main["catalog"]["F" * (k + 1)]
        assert mid["2"].startswith("000102")
        a = read(state, mid, Counter({2: 3}))
        assert ready(a)
        f = read(a, pay, LEFT)
        empty, buy = main["catalog"]["F" * k + "G"]
        assert not empty
        g = read(state, buy, RIGHT)
        assert ready(f) and ready(g)
        for h in state:
            assert f[h][:2] == g[h][:2]
            assert f[h][3] - g[h][3] == 3 * (TURNS[h] + (h == 2))
            assert f[h][2] - g[h][2] == f[h][3] - g[h][3] - (
                3 * (h == 2) + LEFT[h] - RIGHT[h]
            )
        assert g[2][2] == g[2][3] == [34, 131, 246, 377][k]
        for key, row in main["rows"].items():
            if len(key) != k + 1:
                continue
            old = key[:-1].count("F")
            n = key.count("F")
            start = [c + 3 * old, d + 6 * old, ready(state)]
            end = [g[2][2] + 3 * n, g[2][3] + 6 * n, True]
            count = sum(t[3] for t in g.values()) + 3 * n
            assert row == [start, end, count, count]
            short = count - (7 if k == 3 else 0)
            assert control["rows"][key] == [
                start,
                end,
                short,
                short - control["loss"][k],
            ]
        state = g
    print(
        "30 prefixes. Return leads 0,8,2,0. Final donor receipts 377+3 per F. Width 18 loses 14."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for the native replay.")
    check()
