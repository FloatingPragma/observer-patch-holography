"""A signed six-contact constraint from the same replies that recover 33's funding."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "timing.py"))
R = T["R"]
BIDS = run_path(str(HERE / "bids.py"))


def measured(panel, maps, close):
    """Match the six relevant contacts per endpoint and the closing marks by ordinal."""
    assert (close[0], close[33], close[85]) == (0, 82, 219)
    for arm, events in maps.items():
        late = int(arm == "late")
        def payment(u, i, v, j):
            key, tag = events[u, i]
            assert not tag and events[v, j] == (key, 1)
            return key

        # B34 to V33. Subtraction is used on the two incoming pairs at 7 and 35.
        assert payment(16, 207-late, 7, 210) == (16, 7, 35, "")
        payment(18, 214, 7, 211)
        payment(18, 215, 35, 195)
        payment(52, 178, 35, 196)
        payment(52, 179, 33, 190-late)
        for mark, issue, receipt, j in ((9, 12, 13, 2), (483, 486, 523, 87)):
            issue -= 3*late
            payment(33, issue, 16, receipt-late)
            assert mark-late < issue and receipt-late < 3-late+6*j
            assert events[16, 3-late+6*j] == ((16, 7, j+1, ""), 0)
        w = bytes.fromhex(panel["arms"][arm]["words"]["33"])
        v = []
        for i, op in enumerate(w, 1):
            if op == 3 and len(v) < 86:
                v.append(i+next(k for k, x in enumerate(w[i:]) if x < 3))
        assert [v[j]+late for j in (0, 33, 85)] == [9, 190, 483]
        assert [sum(c >= 3 for c in w[v[0]:i]) for i in v] == close
        for j in range(87):
            yield events[16, 7-late+6*j], 16, 3*j
        for j, i in enumerate(v):
            yield events[33, i], 33, close[j]


def fit(order, links, marks, d, base33, strict, error=F(1, 2), base16=18*73):
    """One integer unit is 1/73 of a comparison slot, subdivided for strict order."""
    turn = 876
    unit = 85*(len(order)+1)
    windows = {}

    def impose(key, lo, hi):
        assert int(lo*unit) == lo*unit and int(hi*unit) == hi*unit
        lo, hi = int(lo*unit), int(hi*unit)
        if key in windows:
            a, b = windows[key]
            lo, hi = max(lo, a), min(hi, b)
        assert lo <= hi
        windows[key] = lo, hi

    for j in range(74):
        impose((7, 16, j+1, ""), turn*j, turn*j)
    for j in range(88):
        t = turn*j+584-d
        impose((16, 7, j+1, ""), t, t)
    for (key, receipt), site, n in marks:
        assert receipt
        origin, step = (base16, 292) if site == 16 else (base33, 340)
        centre = origin + step*n - d
        impose(key, centre-step*error, centre+step*error)

    times = {}
    for x in order:
        t = times.get(x, -unit*(1+d*unit))
        if x in windows:
            lo, hi = windows[x]
            t = max(t, lo)
            if t > hi:
                return False
        times[x] = t
        for y, delta in links[x]:
            limit = t+delta*d*unit+int(strict)
            times[y] = max(times.get(y, limit), limit)
    assert all(lo <= times[x] <= hi for x, (lo, hi) in windows.items())
    assert all(times[y]-times[x] >= delta*d*unit+int(strict)
               for x in order for y, delta in links[x])
    return True


def check():
    data = R["load"]("books.json.gz", R["DIGEST"])
    old = R["load"]("sweep.json.gz", R["SWEEP"])
    new = R["load"]("bids.json.gz", BIDS["DIGEST"])
    limit = F(83*53-136*32, 2*(83+136))
    assert limit == F(94, 876) == F(47, 438)
    assert F(2, 12) > limit and F(3, 12) > limit
    assert F(2, 3)-2*limit == F(33, 73)
    assert F(61, 316) < F(19, 85)
    for name in sorted(new):
        panel = data[name]
        answers = {int(k): (a["early"]["direct"], a["late"]["direct"])
                   for k, a in (old[name] | new[name]).items()}
        close = BIDS["decode"](answers)[3]
        maps = {}
        order, links = T["paired"](panel, maps)
        marks = list(measured(panel, maps, close))
        assert len(marks) == 2*(86+87)
        # Three weak vertices and one strict point fill the open triangle.
        assert fit(order, links, marks, 0, 2412, False, F(19, 85), F(96*73, 5))
        assert fit(order, links, marks, 0, 2336, False)
        assert fit(order, links, marks, 73, 2336, True)
        assert fit(order, links, marks, 94, 2318, False)
        assert not fit(order, links, marks, 94, 2318, True)
    return len(new), limit


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
