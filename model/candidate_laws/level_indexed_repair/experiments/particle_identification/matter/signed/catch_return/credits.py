"""Read the first three arrivals on complete Level 4 and 5 spheres."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
chart = run_path(str(HERE / "size_chart.py"))
FILE = HERE / "credit_words.json"
ARMS = ("ordinary", "minus-one", "three")


def listeners(level):
    result = []
    for j, (face, offset, *_) in enumerate(chart["TESTS"]):
        t = 2 * face * 4**level + offset
        around = chart["links"](level, t)
        result.append((around[0], around[2 if j == 7 else 1]))
    assert len(set(u for pair in result for u in pair)) == 16
    return result


def compare(group, length=3):
    """Report only a unique response. Never resolve a tie by the true level."""
    distinct = [len(set(v[:length])) for v in group]
    if any(len(v) < length for v in group):
        return "short"
    if sorted(distinct) == [2] + [3] * 7:
        return distinct.index(2)
    return "ambiguous"


def read(level, reverse, raw, length=3):
    def priority(v):
        return sorted(
            (u for u in chart["links"](level, v) if not chart["geom"]["drains"](level, u)),
            reverse=reverse,
        )

    pairs = listeners(level)
    assert set(raw["watch"]) == {str(u) for pair in pairs for u in pair}
    called = Counter()
    groups = [[], []]
    for pair in pairs:
        for i, u in enumerate(pair):
            stream = bytes.fromhex(raw["watch"][str(u)])
            got = []
            for byte in stream:
                op = byte & 7
                assert op < 6 and len(got) < length
                if op < 3:
                    continue
                v = priority(u)[op - 3]
                got.append(op)
                issued = [k for k in bytes.fromhex(raw["pay"][str(v)])
                          if k & 7 < 3 and chart["links"](level, v)[k & 7] == u]
                assert issued[called[v, u]] >> 3 == byte >> 3
                called[v, u] += 1
            groups[i].append(got)
    assert set(raw["pay"]) == {str(v) for v, _ in called}
    return groups


def geometry():
    for level in (4, 5, *range(12, 20), 202):
        active = lambda u: not chart["geom"]["drains"](level, u)
        for j, pair in enumerate(listeners(level)):
            for u in pair:
                near = [v for v in chart["links"](level, u) if active(v)]
                assert active(u) and len(near) == (2 if j == level % 8 else 3)
                assert any(all(active(w) for w in chart["links"](level, v)) for v in near)


def audit(data):
    geometry()
    scores = {arm: Counter() for arm in ARMS}
    assert len(data) == 24
    for level in (4, 5):
        for seed in (1477, 1478):
            for reverse in (0, 1):
                for arm in ARMS:
                    raw = data[f"{level}/{seed}/{reverse}/{arm}"]
                    for group in read(level, reverse, raw):
                        guess = compare(group)
                        result = ("correct" if guess == level else "wrong") if isinstance(guess, int) else guess
                        scores[arm][result] += 1
                        if arm == "ordinary":
                            assert guess == level and compare(group, 2) == "ambiguous"
                            assert all(len(set(w[:2])) == 2 for w in group)
    assert scores == {
        "ordinary": Counter(correct=16),
        "minus-one": Counter(correct=12, ambiguous=4),
        "three": Counter(correct=1, ambiguous=15),
    }
    for arm, counts in scores.items():
        print(arm, dict(counts))
    return scores


def native(length=3, late=False):
    sys.path.insert(0, str(HERE.parents[4]))
    from engine import Settlement, prepare

    def snapshot(bank, level):
        watch, pay = {}, {}
        claims = Counter()
        for pair in listeners(level):
            for u in pair:
                raw = bytearray()
                count = 0
                for byte in bank.words(u).tobytes():
                    raw.append(byte)
                    code = byte & 7
                    if code >= 3:
                        v = int(bank.a.priority[u, code - 3])
                        assert v >= 0
                        claims[v, u] += 1
                        count += 1
                        if count == length:
                            break
                watch[str(u)] = raw.hex()
        for v in {v for v, _ in claims}:
            pending = {u: n for (payer, u), n in claims.items() if payer == v}
            raw = bytearray()
            for byte in bank.words(v).tobytes():
                raw.append(byte)
                code = byte & 7
                if code < 3:
                    u = int(bank.a.near[v, code])
                    if u in pending:
                        pending[u] -= 1
                        if not pending[u]:
                            del pending[u]
                if not pending:
                    break
            assert not pending
            pay[str(v)] = raw.hex()
        return dict(watch=watch, pay=pay)

    data = {}
    for level in (4, 5):
        for seed in ((1479, 1480) if late else (1477, 1478)):
            for reverse in (0, 1):
                arms = (("ordinary", "three") if reverse else
                        ("ordinary", "three", "left", "right", "both")) if late else ARMS
                for arm in arms:
                    setup = prepare(level, seed=seed, stock=3 if arm == "three" else 4,
                                    reverse_priority=bool(reverse))
                    if arm == "minus-one":
                        f, t, *_ = chart["TESTS"][1]
                        u = 2 * f * 4**level + t
                        assert setup.stock[u] == 4
                        setup.stock[u] -= 1
                    if arm in ("left", "right", "both"):
                        sites = ((1476, 1), (2242, 0)) if level == 4 else ((4466, 0), (4380, 2))
                        for group, (u, hand) in zip(("left", "right"), sites, strict=True):
                            if arm in (group, "both"):
                                assert setup.stock[u] == 4
                                setup.stock[u] -= 1
                                setup.hand[u] = hand
                    key = f"{level}/{seed}/{reverse}/{arm}"
                    for backwards in (False, True):
                        bank = Settlement(setup).advance(reverse=backwards)
                        assert bank.settled
                        words = snapshot(bank, level)
                        if backwards:
                            assert data[key] == words
                        else:
                            data[key] = words
                        del bank
                print(level, seed, reverse, "all openings settled", flush=True)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Use --native to replay, --record to create a missing archive.")
    if sys.argv[1:]:
        data = native()
        if sys.argv[1:] == ["--record"] and not FILE.exists():
            with FILE.open("x", encoding="utf-8", newline="\n") as out:
                out.write(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n")
        assert data == json.loads(FILE.read_text(encoding="utf-8"))
    audit(json.loads(FILE.read_text(encoding="utf-8")))
