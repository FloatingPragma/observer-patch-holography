"""Predict on the probe copy before scoring P's free signal on a separate copy."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "read.py"))
F = run_path(str(HERE / "predict.py"))
DIGEST = "2ceee6b7397aeeb97d50bd597bce3b9d18b2e85e3104c62f8f5b554094ffbffd"


def chart(layout):
    ids = layout["sites"]
    doors = [[(ids + [layout["sink"]]).index(u) for u in d] for d in layout["doors"]]
    slots = [
        {ids.index(v): 3 + i for i, v in enumerate(s) if v >= 0}
        for s in layout["incoming"]
    ]
    return doors, slots


def audit(layout, initial, row, ready):
    # Layout, hidden settings and other stations' reports enter only the audit.
    graph = chart(layout)
    n = len(layout["sites"])

    def apply(cut, i, m, books):
        stock = [m * int(j == i) for j in range(n)]
        return B["BASE"]["R"]["settle"](
            layout, graph, stock, *cut, [bytes.fromhex(w) for w in books], 1
        )[:2]

    opening = layout["first"][:14] + list(initial)
    cut = apply((opening, 0), 13, 300, row["words"])
    assert tuple(cut[0][:14]) == ready
    probe = cut
    assert len(row["probe"]) == 27
    for records in row["probe"]:
        probe = apply(probe, 8, 1, records)
    apply(cut, 13, 3000, row["signal"])


def observed(layout, signal):
    """Read on P alone. Each intake includes S throughout the tested horizon."""
    _, slots = chart(layout)
    sponsor, reply = slots[12][13], slots[12][1]
    groups = []
    pending = []
    for v in bytes.fromhex(signal[12]):
        if v >= 3:
            pending.append(v)
        elif pending:
            assert pending.count(sponsor) == 1 and pending.count(reply) <= 1
            groups.append(pending.count(reply))
            pending = []
            if len(groups) == F["HORIZON"]:
                return bytes(groups)
    raise AssertionError("P had too few intakes")


def difference(a, b):
    return next((j for j, (x, y) in enumerate(zip(a, b, strict=True), 1) if x != y), 0)


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = iter(json.loads(raw))
    charts = B["BASE"]["E"]["load"](HERE.parent / "books.json.gz")
    bad = Counter()
    group = Counter()
    for k in range(4):
        plain = charts[k * 4]
        core = F["fixed"](plain)
        counts = Counter()
        matched = set()
        pair = []
        for depth in range(4):
            layout = charts[k * 4 + depth]
            for initial in product(range(3), repeat=depth):
                row = next(rows)
                # Only B's issue count and returned bits enter the calculation.
                issued, bits = F["local"](
                    bytes.fromhex(row["words"][8]),
                    [bytes.fromhex(w[8]) for w in row["probe"]],
                )
                answer, ready, sends = F["predict"](core, issued, bits)
                control, *_ = F["predict"](core, issued, bits, True)
                audit(layout, initial, row, ready)
                actual = observed(layout, row["signal"])
                assert answer == actual
                bad[difference(control, actual)] += 1
                if initial in ((1, 2), (1, 2, 1)):
                    pair.append(
                        (
                            row["journal"],
                            row["words"][8],
                            [w[8] for w in row["probe"]],
                            actual,
                        )
                    )
                if initial == (0, 0):
                    assert actual[240:242] == bytes((0, 1)) and control[
                        240:242
                    ] == bytes((1, 0))
                if depth == 0:
                    reference = actual
                    common = row["journal"]
                    assert list(plain["words"]) == row["words"]
                first = difference(reference, actual)
                same = row["journal"] == common
                if same:
                    matched.add(actual)
                assert same == (issued == 4)
                assert first == (
                    6 if not same else (64 if bits[0] else (137 if bits[1] else 0))
                )
                counts[first] += 1
                group[issued, len(sends)] += 1
                if initial in ((0,), (1,)):
                    assert bits[:6] == (
                        (0, 1, 0, 0, 1, 0) if initial == (0,) else (1, 0, 0, 1, 0, 0)
                    )
                    assert actual[first - 1] == 1 and reference[first - 1] == 0
        assert counts == {0: 1, 6: 17, 64: 13, 137: 9}
        assert len(matched) == 13
        assert len(pair) == 2 and pair[0] == pair[1]
    assert next(rows, None) is None and bad == {0: 140, 241: 20}
    print("160 forecasts, 1,000 marks each. Per priority and payer:", dict(counts))
    print(
        "At equal earlier journals, 13 reply sequences. Nearest-return control:",
        dict(bad),
    )
    print("Prior issues and probe bits used:", dict(group))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
