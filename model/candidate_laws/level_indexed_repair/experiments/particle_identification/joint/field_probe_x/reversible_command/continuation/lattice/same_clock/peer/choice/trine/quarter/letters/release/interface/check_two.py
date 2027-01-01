"""Compare clock products with J's independent private-report records."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REG = run_path(str(HERE / "registration.py"))
PRIVATE = run_path(str(HERE.parents[1] / "check.py"))
Q = REG["Q"]
DIGEST = "56c476fcbd01ac72c5515e734089470b7b18016ed09e1407f6362693f0e5b231"
AXES = (0, 1, 2, 4, 7, "T")


def get(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def rank(rows):
    pivots = {}
    for row in rows:
        row = list(map(F, row))
        for j, base in pivots.items():
            if row[j]:
                row = [s - row[j] * b for s, b in zip(row, base, strict=True)]
        if any(row):
            j = next(i for i, y in enumerate(row) if y)
            pivots[j] = [x / row[j] for x in row]
    return len(pivots)


def minimal():
    keys = [list(Q["enroll"](a, h)) for a, h in product(AXES, range(2))]
    data = []
    for m in range(64):
        vals = []
        for k in keys:
            tally = 0
            for v, t in k:
                bits = sum(
                    ((t >> i) & 1) << (2 * i) | (((t ^ v) >> i) & 1) << (2 * i + 1)
                    for i in range(3)
                )
                tally += (-1) ** ((m & bits).bit_count())
            vals.append(F(tally, len(k)))
        data.append(vals)
    direct = {m for m in range(64) if all(m & p != p for p in (3, 12, 48))}

    def panel(*writers):
        return rank(
            data[m] for m in sorted({b ^ d for d in direct for b in (0, *writers)})
        )

    assert panel() == 4 and rank(data) == 8
    assert max(panel(m) for m in (1, 2, 4, 8, 16, 32, 62, 52, 19)) == 6
    assert panel(52, 19) == 8


def receive(lab, shot, i):
    assert lab["mount"] == shot["mount"]
    cell = lab["cells"][i]
    e = cell["e1"]
    y = cell["y"]
    r = lab["parent"][str(y)]
    assert (shot["source"], shot["outlet"], shot["receiver"]) == (e, y, r)
    chart = {int(u): v for u, v in lab["chart"].items()}
    parent = {int(u): v for u, v in lab["parent"].items()}
    assert len(shot["rows"]) == 64
    outcomes = {}
    for v, t in product(range(8), repeat=2):
        key = f"{v}{t}0"
        old = {int(u): bytes.fromhex(w) for u, w in lab["records"][key + "7"].items()}
        forecast, visits = REG["expose"](cell, "e1", 1, chart, parent, old)
        assert visits == ((cell["g"], 3), (cell["v"], 2), (y, 3))
        out = shot["rows"][key]
        assert out["front"] == [0, forecast] and out["outlet"] == old[y][:1].hex()
        # Direct N ended with Y's outgoing hand just past the reader.
        # Audit all additional outgoing contacts in cyclic order.
        extra = {int(h): bytes.fromhex(w) for h, w in out["words"].items()}
        assert sum(map(len, extra.values())) == 16 and len(extra[r]) == 1
        assert chart[r][1][extra[r][0] % 8 - 3] == y and extra[r][0] % 8 >= 3
        for h, n in visits:
            first = (next(b % 8 for b in reversed(old[h]) if b % 8 < 3) + 1) % 3
            assert [b % 8 for b in extra[h] if b % 8 < 3] == [
                (first + i) % 3 for i in range(n)
            ]
        outcomes[v, t] = REG["C"]["sign"](bytes.fromhex(out["outlet"])[0]) * (
            1 - 2 * out["front"][1]
        )
    return outcomes


def test(lab, old, shots):
    a, b = (receive(lab, s, i) for i, s in enumerate(shots, 1))
    estimate = {k: a[k] + b[k] - 1 for k in a}
    assert old["mount"] == lab["mount"]
    j = lab["root"]
    arms = [p[-2] for p in old["paths"]]
    port = [arms.index(h) for h in lab["chart"][str(j)][1]]

    def result(k):
        word = bytes.fromhex(old["rows"][f"{k[0]}{k[1]}0"]["tell"][str(j)])
        return 1 - 2 * PRIVATE["predict"](word, port)[1]

    mismatches = {k for k in estimate if estimate[k] != result(k)}
    assert mismatches == set(product((3, 4), range(8)))
    for axis, h in product(AXES, range(2)):
        keys = list(Q["enroll"](axis, h))
        n = len(keys)
        ca, cb = [sum(obs[k] == 1 for k in keys) for obs in (a, b)]
        predicted = ca + cb - n
        assert predicted == sum(result(k) == 1 for k in keys)
        assert (ca, cb, predicted) == (
            (24, 24, 16) if axis == 0 else (28, 52, 16) if axis == "T" else (20, 20, 8)
        )
    print(lab["mount"], "12 predicted counts, 16 out-of-domain failures")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    minimal()
    direct = get(HERE.parents[2] / "books.json.gz", REG["R"]["DIGEST"])
    control = get(HERE.parents[1] / "books.json.gz", PRIVATE["DIGEST"])
    shots = get(HERE / "two.json.gz", DIGEST)
    assert len(direct) == 3 and len(shots) == 6
    for i, (lab, old) in enumerate(zip(direct, control, strict=True)):
        test(lab, old, shots[2 * i : 2 * i + 2])
