"""Join the two sets of q97 clocks. Subtract elapsed times without aligning origins."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIVE = run_path(str(HERE / "five.py"))
C = FIVE["C"]
UNIT = 39936  # common multiple of 2*312 and 2*1536
GAP = UNIT // 1536
END = UNIT // 312
READERS = (*FIVE["READERS"], 18, 29)


def dates(u, word, h, shift, groups=115, *, last=0):
    """Use only the current and earlier codes. The slot at 29 follows its first send."""
    early = (u == 16 and word[1] == 5) or (u == 33 and word[1] == 1)
    start, group = {16: (3 + early, 0), 7: (4, -1), 33: (5 + early, 0),
                    35: (3, -2), 52: (0, -2), 18: (0, -2), 29: (0, -1)}[u]
    c = 17*UNIT//2 - h//2
    b = 9*UNIT + shift
    issue = {
        16: (2*UNIT+h, 2*UNIT-h, 2*UNIT),
        7: (8*UNIT+2*h, 8*UNIT, 8*UNIT+h),
        33: (c, c+(3*early-2)*h, c-h),
        35: (b, b-2*h, b-h),
        18: (3*UNIT, 3*UNIT+h, 3*UNIT-h),
    }
    doors = {
        16: (-2*UNIT, -UNIT, (2*early-1)*3*h//2),
        7: (3*UNIT, 4*UNIT, 5*UNIT),
        18: (-2*UNIT+h, -UNIT+h, -UNIT//2-2*h+shift),
        29: (3*UNIT+h, 4*UNIT+h, 5*UNIT+h),
    }
    sent = 0  # 52 starts at the cut.
    earlier = word[:start].count(4)
    assert word[start] >= 3
    for i in range(start, len(word)):
        code = word[i]
        if code >= 3:
            if i == start or word[i-1] < 3:
                group += int(i != start)
                first = i
            if group == groups:
                return
            place = i - first
            if u in doors:
                phase = doors[u][code-3]
            elif u == 52:
                if place == 2:
                    assert code == 5
                phase = (-3*UNIT//2-h//2, -UNIT+shift, last)[place]
            else:
                phase = (11+2*place)*UNIT//2
                if code == 4:
                    assert place == 1
                    phase += (3*earlier-int(u == 35))*h
                    earlier += 1
        else:
            if word[i-1] >= 3:
                burst = i
            if u == 52:
                phase = 9*UNIT//2 + (sent-1)*h
            elif u == 29:
                phase = 9*UNIT + (i-burst-(1-word[burst]) % 3)*h
            else:
                phase = issue[u][code]
            sent += 1
        if group >= 0:
            yield i, 12*UNIT*group + phase
    raise AssertionError("Incomplete clock window")


def price(u, v, h):
    if {u, v} == {16, 33}:
        return 7*UNIT//2 + h
    if {u, v} == {18, 35}:
        return 5*UNIT//2 - h
    return 2*UNIT


def contrast(local, watch):
    """At 33 match both exchanges. All subtractions inside the reader are local."""
    # For 16 and 52 take the first dated payment to 33 and the next reply.
    arrivals = {watch[33][i][0]: i for i in local[33] if watch[33][i][1] is None}
    elapsed, intake, answer = {}, {}, {}
    for u in (16, 52):
        launch = next(i for i in local[u] if watch[u][i][1] == 33)
        receipt = arrivals[watch[u][launch][0]]
        reply = next(i for i in local[33] if i > receipt and watch[33][i][1] == u)
        key = watch[33][reply][0]
        end = next(i for i in local[u] if watch[u][i] == (key, None))
        assert end > launch
        elapsed[u] = local[u][end] - local[u][launch]
        intake[u] = local[33][receipt]
        answer[u] = local[33][reply]
    return (elapsed[16], elapsed[52], intake[52]-intake[16], answer[16]-answer[52])


def gap_test(words, local, h, shift, last=0):
    """Compare two complete intakes in group one and the wait that moves both."""
    for u, i in ((18, 17), (52, 10), (35, 18)):
        assert words[u][i:i+3] == bytes((3, 4, 5))
    a = local[18][18] - local[18][17]
    x = local[18][19] - local[18][18]
    y = local[52][11] - local[52][10]
    z = local[52][12] - local[52][11]
    assert (a, x) == (UNIT, UNIT//2-3*h+shift)
    assert (y, z) == (UNIT//2+h//2+shift, UNIT-shift+last)
    if last:
        assert a == x and y == z
    assert words[35][21] == 1
    assert local[35][21] - local[35][20] == 3*UNIT//2-2*h+shift
    return a, x, y, z


def compare(row, roster, h, strict):
    watch = {u: [] for u in READERS}
    offset = UNIT//2-h
    edges, order, _ = C["graph"](
        row, roster, None, fixed={}, scale=UNIT//2, watch=watch,
        flight_excess={(18, 35): offset, (35, 18): offset},
    )
    words = {u: bytes.fromhex(row["words"][str(u)]) for u in READERS}
    if strict:
        equal_at_18 = UNIT//2 + 3*h
        # A separate control moves only the third slot at 52.
        cases = ((0, 0), (equal_at_18, 0), (equal_at_18, UNIT//2+13*h//2))
    else:
        cases = ((-UNIT//2 + 3*h, 0), (UNIT, 0))
    for shift, last in cases:
        fixed, local = {}, {}
        marks = gaps = 0
        for u, word in words.items():
            previous = None
            local[u] = dict(dates(u, word, h, shift, last=last))
            for i, t in local[u].items():
                if previous is not None:
                    assert t - previous >= int(strict)
                    if word[i] < 3 and word[i-1] < 3:
                        assert t - previous == h
                        gaps += 1
                previous = t
                x, v = watch[u][i]
                if v is not None:
                    t += price(u, v, h)
                assert fixed.setdefault(x, t) == t
                marks += 1
        extra = 3*UNIT//2 + h
        assert C["solve"]((edges, order, fixed), extra, extra, strict)
        early = words[16][1] == 5
        a, b, d, turn = contrast(local, watch)
        gap_test(words, local, h, shift, last)
        assert turn == (3*early-2)*h
        assert (b, d) == (6*UNIT-7*h//2, UNIT+3*h)
        assert a-b-d == turn + 3*UNIT + 2*h
    return marks, len(edges)-row["loss"], gaps


def reversal(word):
    """Does the old rotation at 33 make time go backwards in the next group?"""
    previous = None
    for i, t in dates(33, word, GAP, 0, groups=116):
        if previous is not None and t < previous:
            assert word[1] == 1 and word[i-1:i+2] == bytes((1, 2, 0))
            assert t-previous == -2*GAP
            k = i-2
            while word[k] >= 3:
                k -= 1
            assert word[k-2] >= 3 and word[k-1:k+1] == bytes((2, 0))
            return 1
        previous = t
    return 0


def calendars(pairs):
    totals = []
    for row, roster in pairs:
        sample = compare(row, roster, GAP, True)
        for h in (0, END):
            assert compare(row, roster, h, False) == sample
        totals.append(sample)
    return tuple(map(sum, zip(*totals, strict=True)))


def later(roster):
    # Pin the decompressed bytes without importing the native acquisition code.
    digest = "be22f0d30d65ab0327c33bb47f6d4b4894131f6133e4ee530d1fe45c62c6223e"
    a, b = FIVE["R"]["load"](HERE / "loop_work/earlier.json.gz", digest).values()
    assert a == b and len(a) == 8
    return [(row, roster) for row in a.values()]


def check():
    pairs = list(FIVE["histories"]())
    late, roster = pairs[1]
    word = bytes.fromhex(late["words"]["33"])
    assert word[654:656] == bytes((4, 5)) and word[:654].count(4) == 104
    cap = dict(dates(33, word, END, 0))
    assert cap[654] == cap[655]
    a, b = run_path(str(HERE / "third.py"))["purchases"]().values()
    assert a == b
    pairs.extend((r, roster) for r in a.values())
    assert len(pairs) == 62
    failures, caps = 0, []
    for row, roster in pairs:
        word = bytes.fromhex(row["words"]["33"])
        slots = dict(dates(33, word, GAP, 0))
        caps.append(max(3*word[:i].count(4) for i in slots
                        if word[i:i+2] == bytes((4, 5))))
        failures += reversal(word)
    assert caps[:2] == [312, 312] and set(caps[2:]) == {300, 303}
    counts = (*calendars(pairs), failures)
    assert counts == (279940, 2784198, 95680, 16)
    transfer = calendars(later(roster))
    assert transfer == (36160, 304232, 12360)
    return counts, transfer


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
