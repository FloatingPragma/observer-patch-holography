"""A complementary cut at 1 minus the whole record probability."""

from pathlib import Path
from runpy import run_path

CUT = run_path(str(Path(__file__).with_name("cuts.py")))
BASE = CUT["BASE"]
width, clash, blocks = (CUT[x] for x in ("width", "clash", "blocks"))


def screen(w, D):
    rules = [[] for _ in range(D + 1)]
    for t in range(D + 1):
        early = width(w[j : t - 1] for j in range(t - 1))
        rules[t].append((0, early + D - t, False))
    for a, b in blocks(w, D):
        early = width(
            w[j:a] for j in range(a) if all(clash(w[j:a], w[h:]) for h in range(a, b))
        )
        for t in range(a + 1, D + 1):
            rules[t].append((b - a, early + D - max(t, b), b < t))
    return rules


def excludes(d, D, table):
    r = d // (D - d)
    if r < 5:
        return False
    for row in table:
        for n, blocked, small in row:
            k = d - blocked
            if k < 0 or (k < n and (small or k < r * (n - k))):
                break
        else:
            return False
    return True


def check():
    assert BASE["c"](5) * 3 > 1
    for D in range(6, 20):
        test = screen("0" * (D - 1) + "1", D)
        assert all(not excludes(d, D, test) for d in range(1, D))
    extra = 0
    for w in sorted(BASE["records"](), reverse=True):
        D = BASE["complexity"](w)
        times = tuple(i for i, bit in enumerate(w, 1) if bit == "1")
        table = screen(w, D)
        first = CUT["options"](w, D)
        new = []
        for d in range(19, D):
            if not excludes(d, D, table):
                continue
            if BASE["audit"](d, D, times)[0] != "open":
                continue
            if CUT["compare"](d, D, first) == "open":
                new.append(d)
        if new:
            print(times, D, new)
            extra += len(new)
    assert extra == 14
    print(extra, "additional strict comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
