"""Decode each opening without access to T or the service order."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
C = runpy.run_path(str(HERE / "completion.py"))
R = C["R"]
ALL = frozenset(range(1, 14))


def contact_order(raw):
    """B's payments to H and T, and their returns, in B's own order."""
    b, h, t = R["B"], R["H"], R["T"]
    code = []
    for byte in bytes.fromhex(raw):
        assert byte < 6
        if byte < 3:
            u = R["NEAR"](b)[byte]
            if u in (h, t):
                code.append("H" if u == h else "T")
        else:
            u = R["IN"](b)[byte-3]
            if u in (h, t):
                code.append("h" if u == h else "t")
    return "".join(code)


def timing(code):
    """Reference numbers with a delayed H reply and an intervening T reply."""
    lag, intervening = set(), set()
    parts = code.split("H")
    assert len(parts) == 14 and parts[0] in ("", "t")
    for k, part in enumerate(parts[1:], 1):
        assert part.count("T") == part.count("h") == 1
        if part.index("T") < part.index("h"):
            lag.add(k)
            if "t" in part[:part.index("h")]:
                intervening.add(k)
    return lag, intervening


def recover(a, code, ask):
    """Ask W only about unresolved choices. No supplied delay flags."""
    b = "".join({"T": ">", "t": "<"}[c] for c in code if c in "Tt")
    d, seen = C["partial"](a, b)
    lag, intervening = timing(code)
    first = (1-d) % 3 + 1
    for n in range(first, 17, 3):
        if n == 1:
            # The opening payment is always A -> T, even if W saw it first.
            seen[n] = 1
            continue
        before = seen[n-1]
        delta = seen[n+1] - before
        assert delta in (0, 1, 2)
        if delta == 1:
            k = n-before
            if k in lag:
                a_first = k in intervening
            else:
                a_first = not ask((n-first)//3, k)
        else:
            a_first = delta == 2
        seen[n] = before+int(a_first)
    assert all(seen[n]-seen[n-1] in (0, 1) for n in range(1, 18))
    word = "".join("A" if seen[n] > seen[n-1] else "B" for n in range(1, 18))
    assert word.startswith("AB") and word.count("A") == 4
    return d, word


def parity(front):
    """A fixed report from W, without a query or a delay flag."""
    return tuple(sum((3*i-k) % 4 == r for i, k in enumerate(front)) % 2
                 for r in range(3))


def correct(pair, bits, lag):
    """Recover the three science parities on either constant convention."""
    assert lag == ALL or not lag
    assert len(bits) == 3 and set(bits) <= {0, 1}
    d, _ = C["partial"](*pair)
    count = 17-sum(v.count("<") for v in pair)
    first = (1-d) % 3 + 1
    residues = (*bits, (count-sum(bits)) % 2)
    counts = [residues[(s-first+int(bool(lag))) % 4] for s in range(1, 5)]
    if first == 1 and lag:
        # The first receipt carries zero instead of the impossible date -1.
        counts[0] ^= 1
        counts[3] ^= 1
    return tuple(sum(counts[j-1:]) % 2 for j in (2, 3, 4))


def check():
    load = R["BASE"]["OLD"]["load"]
    clocks = load(HERE / "timed.json.gz")
    fresh = load(HERE / "transfer.json.gz")
    delays = (set(), ALL, set(range(1, 14, 2)), set(range(2, 14, 2)))
    totals = []
    naive = Counter()
    for i, expected in enumerate(delays):
        b_codes, pairs, decoded = set(), set(), set()
        queries = Counter()
        for original, extra in zip(clocks, fresh, strict=True):
            assert len(extra) == 3
            row = original[2] if i == 0 else extra[i-1]
            code = contact_order(row[0][str(R["B"])])
            pair = C["projections"](row)
            questions = []

            def ask(slot, k):
                questions.append((slot, k))
                return row[1][slot] >= k

            answer = recover(pair[0], code, ask)
            lag, _ = timing(code)
            if not lag or lag == ALL:
                bits = correct(pair, parity(row[1]), lag)
                assert C["complete"](*pair, bits) == answer
                assert bits == C["report"](original[2][1])
            # Only now open the target, preparation and service records.
            assert lag == expected
            assert pair == C["projections"](original[2])
            assert answer == C["verify"](row, lag)
            assert answer == (original[0], C["D"]["arrivals"](original[1]))
            if i == 1 and original[3] is not None:
                assert row == original[3]
                # Deliberately use the early rule without correcting the late date.
                try:
                    old = C["complete"](*pair, C["report"](row[1]))
                except AssertionError:
                    naive["rejected"] += 1
                else:
                    naive["correct" if old == answer else "wrong"] += 1
            assert len(questions) <= 3
            queries[len(questions)] += 1
            decoded.add(answer)
            b_codes.add(code)
            pairs.add((pair[0], code))
        assert len(decoded) == sum(queries.values()) == 660
        totals.append((len(b_codes), len(pairs), dict(queries)))
    assert [r[:2] for r in totals] == [(90, 297), (297, 660), (170, 444), (185, 472)]
    assert totals[1][2] == {0: 660}
    assert naive == {"correct": 6, "wrong": 3, "rejected": 3}
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
