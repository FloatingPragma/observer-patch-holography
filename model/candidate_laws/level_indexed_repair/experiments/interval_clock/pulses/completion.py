"""An observer comparison for a prompt target. Never read the target to decode."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE / "read.py"))
D = R["D"]


def report(front):
    """W has only its ordered H reports. Return exactly three bits."""
    assert len(front) in (5, 6)
    first = 3 if len(front) == 5 else 1+int(front[0] != 0)
    science = [first+3*i-h for i, h in enumerate(front)]
    return tuple(sum(s >= j for s in science) % 2 for j in (2, 3, 4))


def partial(a, b):
    """Number of science arrivals at all payouts except those to W."""
    assert a.count(">") == 4 and b.count(">") == 13
    frequencies = (a.count("<"), b.count("<"))
    d = {(6, 5): 0, (5, 6): 1, (6, 6): 2}[frequencies]
    hits = {"A": iter(D["signature"](a)), "B": iter(D["signature"](b))}
    science = {0: 0, 17: 4}
    for n in range(1, 18):
        who = D["destination"](d, n)
        if who == "A":
            science[n] = next(hits["A"])
        if who == "B":
            science[n] = n-next(hits["B"])
    assert science[17] == 4
    return d, science


def complete(a, b, bits):
    """Fill at most one unknown threshold comparison per science pulse."""
    d, seen = partial(a, b)
    assert len(bits) == 3 and set(bits) <= {0, 1}
    missing = [n for n in range(1, 18) if D["destination"](d, n) == "W"]
    pulses = [1]
    for j, bit in enumerate(bits, 2):
        after = sum(seen[n] >= j for n in missing if n in seen)
        unknown = []
        for n in missing:
            if n not in seen:
                if seen[n-1] >= j:
                    after += 1
                elif seen[n+1] >= j:
                    unknown.append(n)
        assert len(unknown) <= 1
        if unknown:
            pulses.append(unknown[0] if after % 2 != bit else unknown[0]+1)
        else:
            assert after % 2 == bit
            pulses.append(min(n for n, s in seen.items() if s >= j))
    assert pulses == sorted(set(pulses)) and pulses[1] > 2
    word = "".join("A" if n in pulses else "B" for n in range(1, 18))
    assert all(word[:n].count("A") == s for n, s in seen.items())
    return d, word


def check_all():
    """Mathematical extension with adjacent science arrivals allowed."""
    for tail in combinations(range(3, 18), 3):
        path = "".join("A" if n in (1, *tail) else "B" for n in range(1, 18))
        for d in range(3):
            books = {"A": "", "B": ""}
            front = []
            for n, payer in enumerate(path, 1):
                books[payer] += ">"
                who = D["destination"](d, n)
                if who == "W":
                    front.append(path[:n].count("B"))
                else:
                    books[who] += "<"
            assert complete(books["A"], books["B"], report(front)) == (d, path)


def verify(row, late=False):
    """Read the dates actually carried along the H -> B -> T -> W path."""
    a, b, t, w, h = (R[s] for s in ("A", "B", "T", "W", "H"))
    near, inbound = R["NEAR"], R["IN"]
    notes = {int(u): bytes.fromhex(raw) for u, raw in row[0].items()}
    assert sum(map(len, notes.values())) == 208
    paid, got = Counter(), Counter()
    path = defaultdict(list)
    for u, raw in notes.items():
        for byte in raw:
            assert byte < 6
            if byte < 3:
                v = near(u)[byte]
                paid[u, v] += 1
                path[u].append((">", v))
            else:
                v = inbound(u)[byte-3]
                got[v, u] += 1
                path[u].append(("<", v))
    assert paid == got
    # Match the B-H acknowledgements by contact ordinal. The B-T
    # payment must follow each response for the current number to travel.
    assert path[h] == ([("<", b)] + [(">", near(h)[(near(h).index(b)+k) % 3])
                                     for k in range(3)])*13
    timing = [msg for msg in path[b] if msg[1] == h or msg == (">", t)]
    lag = set(range(1, 14)) if late is True else set(late or ())
    assert lag <= set(range(1, 14))
    expected_order = []
    for k in range(1, 14):
        expected_order.extend([(">", h), (">", t), ("<", h)] if k in lag else
                              [(">", h), ("<", h), (">", t)])
    assert timing == expected_order
    assert path[w] == [("<", t)]*len(row[1])
    assert len(path[t]) == 33 and path[t][0][0] == ">"
    incoming = "A"+"".join({a: "A", b: "B"}[u] for arrow, u in path[t] if arrow == "<")
    for actor, first in ((a, (near(a).index(t)+1) % 3), (b, near(b).index(h))):
        assert [u for arrow, u in path[actor] if arrow == ">"] == [
            near(actor)[(first+k) % 3] for k in range(9 if actor == a else 39)]
    idx = near(t).index(path[t][0][1])
    assert all(arrow == (">" if j % 2 == 0 else "<")
               for j, (arrow, v) in enumerate(path[t]))
    assert [v for arrow, v in path[t] if arrow == ">"] == [
        near(t)[(idx+k) % 3] for k in range(17)]
    references = (incoming[:n].count("B") for n in range(1, 18)
                  if D["destination"](idx, n) == "W")
    expected = [k-int(k in lag) for k in references]
    assert row[1] == expected
    return idx, incoming


def projections(row):
    return tuple(R["project"](row, R[name]) for name in "AB")


def check():
    rows = R["BASE"]["OLD"]["load"](HERE / "timed.json.gz")
    pairs, delayed, recovered = defaultdict(set), Counter(), set()
    settings = ((d, t) for d in range(3) for t in combinations(range(1, 13), 3))
    for (d, turns), (opening, inputs, row, late) in zip(settings, rows, strict=True):
        assert (opening, tuple(inputs)) == (d, turns)
        pair = projections(row)
        bits = report(row[1])
        predicted = complete(*pair, bits)
        assert predicted == verify(row) == (d, D["arrivals"](turns))
        pairs[pair].add(bits)
        recovered.add(predicted)
        assert (late is not None) == (turns in D["MENU"].values())
        if late:
            assert verify(late, late=True) == predicted
            assert projections(late) == pair
            assert late[1] == [max(0, p-1) for p in row[1]]
            if report(late[1]) != bits:
                delayed["changed"] += 1
            else:
                delayed["unchanged"] += 1
    assert len(recovered) == 660 and len(pairs) == 297
    assert Counter(map(len, pairs.values())) == {1: 126, 2: 111, 4: 42, 8: 18}
    check_all()
    return len(recovered), delayed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
