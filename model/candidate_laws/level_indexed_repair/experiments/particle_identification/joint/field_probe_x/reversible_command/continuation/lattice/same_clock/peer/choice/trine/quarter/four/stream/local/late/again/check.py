"""Audit continuing comparisons with the original late-choice payment books."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turns.py"))
L = T["L"]
P = T["P"]
LEDGER = L["AUDIT"]["ledger"]


def pay(row, h, w, opening, grants=()):
    return LEDGER(row, h, list(map(bytes.fromhex, w)), opening, {}, {}, grants)[0]


def check_series(row, choice, t, h, q, series, control=False):
    x, g, delta = T["certificate"](row)
    k = row["key"]
    order = T["schedule"](row, control)
    assert len(order) == 22
    start = h
    total = [0] * 22
    for block, step in enumerate(series):
        if block:
            for u, w in zip(order, step["turns"], strict=True):
                h = pay(row, h, w, {u: 1})
                for i, v in enumerate(w):
                    total[i] += sum(a < 3 for a in bytes.fromhex(v))
            assert total == [3 * n for n in x] and h == start
            total = [0] * 22
        else:
            assert not step["turns"]
        before = step["begin"]
        change = [block * delta[i] for i in (0, 11)]
        for field, offset in (
            ("credit", change),
            ("first", [0] * 4),
            ("known", change),
            ("direct", change * 2 + [0, 0]),
        ):
            moved = [
                a - b for a, b in zip(before[field], t["begin"][field], strict=True)
            ]
            if control and block and field == "direct":
                offset[2] += 1 if k == "C" else -1
            assert moved == offset, (k, q, field, moved, offset)
        job = step["reply"]
        target = choice["trials"][q]
        a, b, cut = L["SPLITS"][k][q]
        assert a + b == sum(g) - 22
        h = pay(row, h, job["words"], {0: a}, [(cut, b)])
        for i, v in enumerate(job["words"]):
            total[i] += sum(a < 3 for a in bytes.fromhex(v))
        # Check every local payment at every station and the peer reports
        # on each receipt at 0. Past entries are never rewritten.
        assert job["words"] == target["words"]
        assert job["marks"] == [n + change[1] for n in target["marks"]]
        assert job["report"]["first"] == target["report"]["first"]
        assert job["report"]["known"] == [
            n + m for n, m in zip(target["report"]["known"], change, strict=True)
        ]
        assert job["report"]["direct"] == [
            n + m
            for n, m in zip(
                target["report"]["direct"], change * 2 + [0, 0], strict=True
            )
        ]
        q = 1 - q


def check_follow(row, choice, t, h):
    k = row["key"]
    a, b, cut = L["SPLITS"][k][0]
    size, now, other = (20, 24, 16) if k == "A" else (7, 12, 5)
    extra = [[4], [3]] if k == "A" else [[3], [1], [2], [1, 1]]
    original, contrast = choice["trials"]
    for amounts, job in zip(extra, t["follow"], strict=True):
        pay(
            row,
            h,
            job["words"],
            {0: a},
            [(cut, b)] + [(size + i, x) for i, x in enumerate(amounts)],
        )
        assert job["words"][0].startswith(original["words"][0])
        assert job["marks"][: len(original["marks"])] == original["marks"]
    bit = int(bytes.fromhex(t["follow"][0]["words"][0])[now - 1] >= 3)
    other_bit = int(bytes.fromhex(contrast["words"][0])[other - 1] >= 3)
    assert bit + other_bit == 1
    return bit


def check():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "04231db1b923a62b1ca26da3d87662631caec1c19ebcef92738cecf05d6a72ac"
    )
    L["check"]()
    results = {}
    for row, tests in zip(
        json.loads(decompress(L["PATH"].read_bytes())), json.loads(raw), strict=True
    ):
        k = row["key"]
        bits = []
        for choice, t in zip(row["choices"], tests, strict=True):
            h = T["check_turns"](row, choice)
            assert len(t["joint"]) == 2 and len(t["control"]) == 2
            for q, s in enumerate(t["joint"]):
                assert len(s) == 3
                check_series(row, choice, t, h, q, s)
            check_series(row, choice, t, h, 0, t["control"], True)
            bits.append(check_follow(row, choice, t, h))
        assert sum(bits) == 1
        assert tests[0]["begin"] == tests[1]["begin"]
        if k == "C":
            for a, b in zip(
                tests[0]["follow"][1:], tests[1]["follow"][1:], strict=True
            ):
                assert (
                    a["words"][0] == b["words"][0]
                    and a["marks"] == b["marks"]
                    and a["report"] == b["report"]
                )
                assert len(bytes.fromhex(a["words"][0])) in (8, 15)
        results[k, row["reverse"]] = tests
        print(k, row["reverse"], "receipt after reference", bits)
    assert len(results) == 6
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
