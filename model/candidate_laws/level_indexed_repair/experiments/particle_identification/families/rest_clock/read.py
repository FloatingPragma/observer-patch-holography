"""Score the local bracket, source cohort, incoming query, original and its payee."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
MODES = ("fixed", "direct-first", "reset-4", "reset-9", "sham-4", "sham-9")


def books(row, roster, source, reset):
    debits, receipts = Counter(), Counter()
    words = {}
    for name, raw in row["books"].items():
        u = int(name)
        doors, payers, side, stock = roster[name]
        stock += {18: 4, 5: 1, 16: 1, 3: 102}.get(u, 0)
        mark = {18: source, 5: 2, 16: reset}.get(u, 0)
        events = []
        for byte in bytes.fromhex(raw):
            op, tag = byte % 8, byte // 8
            if op < 3:
                v = doors[op]
                assert side == op and mark == tag and stock >= 2
                debits[u, v, tag] += 1
                stock -= 1
                side = (side + 1) % 3
                events.append(("out", v, tag, stock))
            else:
                v = payers[op - 3]
                receipts[v, u, tag] += 1
                stock += 1
                mark |= tag
                events.append(("in", v, tag, stock))
        words[u] = events
    assert debits == receipts
    return words


def originals(row, u):
    return {
        pair: ((word & 0xFFFFFFFF) - 1, word >> 32)
        for pair, word in zip(PAIRS, row["originals"][str(u)], strict=True)
        if word
    }


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        panels = json.load(stream)
    assert len(panels) == 2
    total = 0
    for panel in panels:
        cases = panel["cases"]
        assert set(cases) == {f"{bit}/{mode}" for bit in (1, 8) for mode in MODES}
        for source in (1, 8):
            for mode in MODES:
                rows = cases[f"{source}/{mode}"]
                assert len(rows) == 18
                terminal = {}
                for age, row in enumerate(rows):
                    total += 1
                    reset = 0 if mode.startswith("sham") else 4
                    words = books(row, panel["roster"], source, reset)
                    clock = [(kind, v) for kind, v, _, _ in words[0]]
                    ack, probe = clock.index(("in", 7)), clock.index(("out", 7))
                    assert clock.count(("in", 3)) == 34
                    assert clock[ack + 1 : probe] == [("in", 3)] * age + [("in", 5)]
                    assert sum(kind == "in" for kind, v in clock[:probe]) == 19
                    direct_first = mode == "direct-first" or (
                        mode not in ("fixed", "direct-first")
                        and age >= int(mode.split("-")[1])
                    )
                    inputs = [("in", 16, reset), ("in", 0, source | 2)]
                    if not direct_first:
                        inputs.reverse()
                    pre = [("in", 18, source), ("in", 18, source), ("out", 0, source)]
                    combined = source | 2 | reset
                    assert [w[:3] for w in words[7]] == [
                        *pre,
                        *inputs,
                        ("out", 16, combined),
                    ]
                    assert [w[3] for w in words[7]] == [1, 2, 1, 2, 3, 2]
                    assert [w[:3] for w in words[16]] == [
                        ("out", 7, reset),
                        ("in", 7, combined),
                    ]
                    read = source | (4 if direct_first and reset else 2)
                    date = 4 if direct_first and not reset else 3
                    at7, at16 = originals(row, 7), originals(row, 16)
                    assert {
                        pair: time
                        for pair, (writer, time) in at7.items()
                        if writer == 7
                    } == {read: date}
                    if reset:
                        assert at16 == at7 and at16[read] == (7, 3)
                    else:
                        assert at16 == {read: (16, 1)}
                    assert row["carried"] == {"7": [19, 0], "16": [19, 0]}
                    observation = (
                        row["books"]["7"],
                        row["books"]["16"],
                        row["originals"],
                        row["carried"],
                    )
                    assert terminal.setdefault(direct_first, observation) == observation
                assert len(terminal) == (1 if mode in ("fixed", "direct-first") else 2)
    assert total == 432
    # Tight dark-window example: one initially sharp pointer, unitary cyclic
    # shift, read the final slot; for an n-cycle every nth-root mode is populated.
    for size in (2, 3, 18, 19):
        assert [int(t % size == size - 1) for t in range(size)] == [0] * (size - 1) + [
            1
        ]
    print(
        "432 source-sensitive trials. At both fixed orders ages 0–17 give the same paired reading."
    )
    print(
        "A single marked contact moves the switch from 4 to 9. A tag-muted contact preserves the payments."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
