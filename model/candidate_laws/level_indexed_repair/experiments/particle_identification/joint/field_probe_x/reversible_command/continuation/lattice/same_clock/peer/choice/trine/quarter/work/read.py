"""Price a free job at the final outlet using only measured books and fixed controls."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
Q, D = BASE["Q"], BASE["D"]
DIGEST = "83e5a929cb1ccb74541ff1fbd61dd6102ee65870a31df88e105fc2dfda72039e"


def forecast_signals(lab, outlet, answers):
    """Use L and R to forecast the response at a different location on Z."""

    def tags(axis, negative, flip):
        return [f"{v}{x}{flip}0" for v, x in Q["enroll"](axis, negative)]

    def mark(k):
        (byte,) = bytes.fromhex(lab["records"][k][str(outlet)])
        return int(byte // 8 == 3)

    def measured(axis, negative, f):
        keys = tags(axis, negative, f)
        return F(sum(map(mark, keys)), len(keys))

    for f in (0, 1):
        hi, lo = measured(0, False, f), measured(0, True, f)
        assert (hi, lo) == (F(1, 4), 0)
        for axis in (1, 2, 4, 7, "T"):
            for neg in (False, True):
                pairs = list(Q["enroll"](axis, neg))
                rows = [answers[v, x, f] for v, x in pairs]
                z = -F(sum(r[1] + r[2] for r in rows), len(rows))
                expected = lo + (hi - lo) * (1 + z) / 2
                poles = (F(5, 32), F(3, 32)) if axis == "T" else (F(1, 16), F(3, 16))
                assert measured(axis, neg, f) == expected == poles[neg]


def recover(lab, chart, key):
    """Reconstruct holdings, next doors and masks at the outlet test."""
    hand = dict.fromkeys(chart, 0)
    masks, stock = hand.copy(), hand.copy()
    for u, v in lab["parent"].items():
        stock[int(u)] = int(int(u) != lab["root"])
        hand[int(u)] = chart[int(u)][0].index(v)
    for c, side in zip(lab["cells"], Q["bits"](int(key[-1])), strict=True):
        for k, (target, mask, n) in D["template"]().items():
            u = c[k]
            hand[u] = chart[u][0].index(c[target])
            masks[u] = mask
            stock[u] = n + int(k in D["SUPPLY"]) - D["RETIRE"].count(k)
        stock[c["uv"[side]]] += 2
    for s, word in lab["records"][key].items():
        u = int(s)
        for code in bytes.fromhex(word):
            side = code % 8
            if side >= 3:
                stock[u] += 1
                masks[u] |= code // 8
            else:
                assert side == hand[u]
                hand[u] = (hand[u] + 1) % 3
                stock[u] -= 1
    assert set(stock.values()) == {0, 1}
    return stock, hand, masks


def job(chart, outlet, stock, hand, masks):
    """One surplus until the first vacancy. No choice of simultaneous payer."""
    words = {u: bytearray() for u in chart}
    u = outlet
    stock[u] += 1
    for step in range(1, 31):
        assert stock[u] == 2
        k = hand[u]
        v = chart[u][0][k]
        slot = chart[v][1].index(u)
        words[u].append(8 * masks[u] + k)
        words[v].append(8 * masks[u] + 3 + slot)
        if step > 1:
            assert masks[u] == 7
        hand[u] = (k + 1) % 3
        masks[v] |= masks[u]
        stock[u] -= 1
        stock[v] += 1
        if stock[v] == 1:
            return step, v, {str(s): w.hex() for s, w in words.items() if w}
        u = v
    raise AssertionError("Longer continuation than forecast.")


def audit(lab, extra, answers):
    width, _ = lab["mount"]
    assert extra["mount"] == lab["mount"]
    chart = {int(k): v for k, v in (lab["chart"] | extra["extra"]).items()}
    whole = width == 4
    outlet = 1024 if whole else 32674308
    assert set(map(int, extra["extra"])) == ({1} if whole else set())
    final = {}
    outgoing = {}
    result = {}
    exterior = {}
    helpers = {c[k] for c in lab["cells"] for k in D["template"]()}
    for key, records in lab["records"].items():
        setting = int(key[-1])
        stock, hand, masks = recover(lab, chart, key)
        assert stock[outlet] == 1 and hand[outlet] == 0
        state = tuple((stock[u], hand[u]) for u in chart)
        assert final.setdefault(setting, state) == state
        doors = {
            u: tuple(b % 8 for b in bytes.fromhex(word))
            for u, word in records.items()
            if int(u) not in helpers
        }
        assert exterior.setdefault(setting, doors) == doors
        (incoming,) = bytes.fromhex(records[str(outlet)])
        assert 3 <= incoming % 8 <= 5 and masks[outlet] == incoming // 8
        if setting not in (0, 7):
            assert masks[outlet] == 7
        side = (setting >> 1) & 1
        expected = (1, 1) if whole else (29, 33363975) if side else (28, 33360924)
        count, end, words = job(chart, outlet, stock, hand, masks)
        assert (count, end) == expected
        assert outgoing.setdefault((side, incoming // 8), words) == words
        result[key] = words
    trials = extra["trials"]
    assert set(trials) == {k for k in result if k[:2] in ("10", "14")}
    for key, (paid, withheld, replaced) in trials.items():
        assert withheld == {} and paid == replaced == result[key]
    # The root reads opposite products on M while the full free jobs agree.
    root = str(lab["root"])
    assert tuple(
        BASE["observe"](bytes.fromhex(lab["records"][k][root])[:4])
        for k in ("1404", "1414")
    ) == (-1, 1)
    assert trials["1404"] == trials["1414"]
    forecast_signals(lab, outlet, answers)
    return len(result), len(trials)


def check():
    answers = BASE["check"]()
    labs = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = decompress((HERE / "bids.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = [
        audit(lab, extra, answers)
        for lab, extra in zip(labs, json.loads(raw), strict=True)
    ]
    assert rows == [(1024, 32)] * 3
    return tuple(map(sum, zip(*rows, strict=True)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Inferred payment paths, native three-arm tests:", check())
