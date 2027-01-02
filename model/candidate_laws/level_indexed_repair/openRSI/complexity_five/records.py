"""P's six-bit word and two more contacts, with exact memory comparisons."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "four_states/records.py"))
MACHINES = {
    2: (4659, [[2691, -1764], [3724, 535], [560, 4214], [-532, -742]]),
    3: (
        48139,
        [
            [-1879, 12690, 15732],
            [39906, -11905, -14076],
            [-24984, -20340, -30337],
            [6468, -29694, 5796],
            [-6210, -14628, 15870],
            [-4092, -22476, 25806],
        ],
    ),
    4: (
        232851109,
        [
            [25252475, 7779078, 50326434, -23934366],
            [-69477426, 110516153, 170299584, 121176],
            [117388602, -51272676, 122808713, -95197032],
            [184273866, 55487268, -22810248, 38698961],
            [21663306, 60688188, 28992096, 148275288],
            [-17111448, -11070108, -20730690, -85257990],
            [2278116, 156316626, -70084944, -116535672],
            [-15830568, -89426448, 30007512, -15863076],
        ],
    ),
}


def read():
    OLD["check"]()
    # Count receipts in P's book without assigning periods.
    raw = OLD["decompress"](OLD["SOURCE"].read_bytes())
    assert OLD["sha256"](raw).hexdigest() == OLD["DIGEST"]
    seen = 0
    for i, lab in enumerate(OLD["loads"](raw)):
        p, h, _, s, *_ = lab["sites"]
        incoming = lab["chart"][str(p)][1]
        for branch in lab["runs"].values():
            book = bytes.fromhex(branch["words"][str(p)])
            start, *turns = book.split(bytes(range(3)))
            assert not start

            def reply(t):
                assert t.count(3 + incoming.index(h)) == 1
                value = t.count(3 + incoming.index(s))
                assert value in (0, 1)
                return str(value)

            bits = "".join(map(reply, turns[24:88]))
            assert OLD["dc"](bits[:8]) == 5
            for j in range(6):
                first = 35 + i + 8 * j
                assert bits[first - 25 : first - 25 + 8] == "01010010"
                seen += 1
            offset = (7 - i) % 8
            future = bits[7:]
            assert future[7 - offset :][:55] == "0100101" + "00100101" * 6
    assert seen == 36
    print(seen, "aligned windows")


def check():
    read()
    word = "01010010"
    assert OLD["dc"](word[:6]) == 5
    classical = {2: Q(4, 27), 3: Q(1, 4), 4: Q(1024, 3125)}
    for d, (denom, rows) in MACHINES.items():
        assert len(rows) == 2 * d and all(len(row) == d for row in rows)
        for i in range(d):
            for j in range(d):
                assert sum(row[i] * row[j] for row in rows) == (i == j) * denom**2
        v = r = [1] + [0] * (d - 1)
        probs = []
        for step, bit in enumerate(map(int, word), 1):
            block = rows[d * bit : d * (1 + bit)]
            v = [sum(x * y for x, y in zip(row, v, strict=True)) for row in block]
            r = [sum(x * x * y for x, y in zip(row, r, strict=True)) for row in block]
            probs.append(
                (
                    Q(sum(x * x for x in v), denom ** (2 * step)),
                    Q(sum(r), denom ** (2 * step)),
                )
            )
        quantum, dephased = probs[5]
        assert dephased < classical[d] < quantum
        if d == 3:
            assert quantum > classical[4]
        next_one = probs[6][0] / quantum
        assert (next_one > Q(1, 2)) == (d == 2)
        print(
            d,
            "levels. Six-bit, dephased, next 1, eight-bit",
            *(float(p) for p in (quantum, dephased, next_one, probs[7][0])),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
