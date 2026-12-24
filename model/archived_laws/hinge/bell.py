"""The four terminal comparisons in the issued T preparation, on cells 0 and 1."""

from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from . import memory

ARCHIVE = "b3efb4327560bc85510ca506ca1e7c073740f22f8bcc2d1736d9e0156dc6ff7c"
TAPE = Path(__file__).with_name("records") / "t_questions.json"
PREP = ("ZI", "IY", "XZ", "IX", "IY", "XZ")
PAIRS = ("YX", "YY", "ZX", "ZY")
SIGNS = (-1, 1)


def frames(tag):
    """Two local output conventions fixed by the six earlier shared signs."""
    a, b, c, d, e, f = tag
    left = {"X": b * c * d, "Y": a * b * c * d, "Z": a}
    right = {"X": b * c * d * e * f, "Y": e, "Z": b * c * d * f}
    return left, right


def prepare(tag):
    state = memory.blank(2)
    weight = Fraction(1)
    for cmd, sign in zip(PREP, tag, strict=True):
        weight *= memory.chance(state, cmd, sign)
        state = memory.check(state, cmd, sign)
    return state, weight


def joint(state, pair, reverse):
    """Read every terminal branch with both of the candidate's actual updates."""
    commands = (pair[0] + "I", "I" + pair[1])
    result = {}
    for answers in product(SIGNS, repeat=2):
        prob = Fraction(1)
        now = state
        for i in (1, 0) if reverse else (0, 1):
            prob *= memory.chance(now, commands[i], answers[i])
            now = memory.check(now, commands[i], answers[i])
            if not prob:
                break
        result[answers] = prob
    return result


def exact():
    correlations = []
    for tag in product(SIGNS, repeat=6):
        state, weight = prepare(tag)
        assert weight == Fraction(1, 64)
        left, right = frames(tag)
        row, marginals = [], {}
        for pair in PAIRS:
            p = joint(state, pair, False)
            assert p == joint(state, pair, True)
            assert sum(p.values()) == 1 and min(p.values()) >= 0
            for i, axis in enumerate(pair):
                plus = sum(v for a, v in p.items() if a[i] == 1)
                assert marginals.setdefault((i, axis), plus) == plus
            value = sum(a * b * w for (a, b), w in p.items())
            row.append(left[pair[0]] * right[pair[1]] * value)
        correlations.append(tuple(row))
    (unique,) = set(correlations)
    return unique


def extract(path):
    """Lossless projection of both signed books and their controls onto T.

    In each of 384 blocks, T occupies the first 18 eight-entry trials.
    The other 19 settings occupy the remaining entries. Each T page has
    both authors, so either cell has this exact same sequence.
    """
    raw = gzip.decompress(Path(path).read_bytes())
    if sha256(raw).hexdigest() != ARCHIVE:
        raise ValueError("Unexpected signed archive")
    data = json.loads(raw)
    traces = {}
    for name, case in data["cases"].items():
        assert case["prefix"] == 4061 and len(case["pages"]) == 270557
        records = case["pages"][4061:]
        by_setting = {}
        # 28 pairs, both orders, including helper copies. 694 paired posts per block.
        for block in range(384):
            start = 694 * block
            for i, (x, y, order) in enumerate(product("XYZ", "XYZ", ("01", "10"))):
                ports = [(0, 2), (1, 1), (0, 3), (1, 0), (1, 1), (0, 3)]
                terminal = [(0, "XYZ".index(x)), (1, "XYZ".index(y))]
                ports += terminal if order == "01" else terminal[::-1]
                byte = 0
                for t, (h, k) in enumerate(ports):
                    entry = data["entries"][records[start + 8 * i + t]]
                    assert entry[1] == [h, 1 - h]
                    ((port, sign),) = entry[-1]
                    assert port == k and sign in SIGNS
                    byte = 2 * byte + int(sign > 0)
                by_setting.setdefault(x + y + order, bytearray()).append(byte)
        traces[name] = {k: v.hex() for k, v in by_setting.items()}
    return {"source": ARCHIVE, "traces": traces}


def observed(tape, names, orders=("01", "10"), orient=True):
    """One signed sum and a trial count per pair, without cuts on the prefix."""
    totals = []
    for pair in PAIRS:
        total = n = 0
        for name, order in product(names, orders):
            raw = bytes.fromhex(tape["traces"][name][pair + order])
            assert len(raw) == 384
            for byte in raw:
                tag = [1 if byte & (128 >> j) else -1 for j in range(8)]
                left, right = frames(tag[:6])
                sign = left[pair[0]] * right[pair[1]] if orient else 1
                total += tag[6] * tag[7] * sign
                n += 1
        totals.append((total, n))
    return totals


def contrast(values):
    a, b, c, d = values
    return -a - b - c + d


def main():
    pred = exact()
    print("prediction", *pred, "CHSH", contrast(pred))
    tape = json.loads(TAPE.read_text())
    for mode in ("signed", "control"):
        names = ("321/" + mode, "881/" + mode)
        for orders in (("01",), ("10",), ("01", "10")):
            totals = observed(tape, names, orders)
            print(mode, *orders, totals, float(contrast(Fraction(*v) for v in totals)))
        raw = observed(tape, names, orient=False)
        print(mode, "unoriented", raw, float(contrast(Fraction(*v) for v in raw)))


if __name__ == "__main__":
    main()
