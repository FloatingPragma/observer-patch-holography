"""Check the two local forecasts on singles and pairs of added grants."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEN = run_path(str(HERE / "ten.py"))
PANEL = run_path(str(HERE / "panel.py"))
W = PANEL["W"]
OUT = run_path(str(HERE / "outside.py"))
R = W["R"]
P = R["P"]
T = R["T"]
PATHS = R["PATHS"]


def trials(size):
    name, digest = {
        10: ("ten", "116c207eff39e778a2dd9ff54974c341a03477f4e0229445de660e8fd879619e"),
        11: (
            "eleven",
            "e969f33c6c00e6232b5e06c0a219f073df82d6861c72c81b14bfb0a061ee3f70",
        ),
    }[size]
    data = T["F"]["archive"](HERE, name, digest)
    assert data.keys() == {a + "/" + k for a in "ABC" for k in TEN["menu"](size)}
    raw = (R["N"]["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    for key, entry in data.items():
        tag, mode, k = key.split("/")
        _, r = T["F"]["disclosed"](
            "plain/" + tag + "/" + k, dict(entry, words={}), source
        )
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): R["N"]["S"]["answer"](int(u), bytes.fromhex(b), ports)
            for u, b in entry["words"].items()
        }
        yield (tag, mode, k), w, r, entry["front"]


def signed(w):
    for triple in R["COUNTS"]["frontiers"](w):
        a, b, c = [OUT["score"](w, cut) for cut in triple]
        yield b - a, c - b


def stops(w, r):
    a = P["marked"](w, r, 131, 170)
    b = P["marked"](w, r, 170, 135)
    sends = [i for i, event in enumerate(w[170]) if event == (0, 131)]
    out = ""
    for j, i in P["TEST"]:
        t, _, end = a[i - 1]
        s, k, launch = b[j - 1]
        issue = sends[i - 1]
        yes = (
            end
            and launch
            and 1 <= issue - k <= 3
            and not any(inc for inc, _ in w[170][k + 1 : issue + 1])
        )
        out += "1" if yes else "0"
    if out == "111":
        P["read"](w, r)
    return out


def existence(w, r, edges, mode, area=PANEL["PANEL"]):
    # A calendar of the closes for checking consistency only. Propagate
    # dates along every signed dependency, even outside the selected books.
    from collections import defaultdict, deque

    dates = {}
    high = T["CHAIN"]["count"](w, r["sink"], True)[0]
    for u in area:
        n = r["start"][str(u)][0]
        for i, (inc, _) in enumerate(w[u]):
            n += inc
            if inc and (i + 1 == len(w[u]) or not w[u][i + 1][0]):
                dates[u, n] = high[u][i][1]
    if mode == "168":
        assert dates[174, 14] == 10
        dates[174, 14] += 1
    assert all(dates[y] == dates[x] + 1 for x, y in edges)
    # Check the strict extension by carrying the latest dated predecessor.
    mail = defaultdict(deque)
    todo = deque(w)
    positions = Counter()
    credits = {u: r["start"][str(u)][0] for u in w}
    prior = Counter()
    while todo:
        u = todo.popleft()
        while positions[u] < len(w[u]):
            i = positions[u]
            inc, v = w[u][i]
            if inc:
                if not mail[v, u]:
                    break
                prior[u] = max(prior[u], mail[v, u].popleft())
                credits[u] += 1
                if i + 1 == len(w[u]) or not w[u][i + 1][0]:
                    q = dates.get((u, credits[u]))
                    if q is not None:
                        assert q > prior[u]
                        prior[u] = q
            elif v != r["sink"]:
                if not mail[u, v]:
                    todo.append(v)
                mail[u, v].append(prior[u])
            positions[u] += 1
    assert all(positions[u] == len(w[u]) for u in w)
    assert not any(mail.values())
    return dates


# These four purchases already force the two choices of eleven books.
WITNESSES = {
    ("A", "106", "27-44-71"),
    ("A", "106", "27-50-71"),
    ("A", "168", "27-44-71"),
    ("A", "96", "27-44-50"),
}


def local_reports(w, r, p):
    def before(u, v, i):
        n, j, _ = P["marked"](w, r, u, v)[i - 1]
        cut = n - r["start"][str(u)][0]
        return w[u][: j + 1], p[str(u)][:cut]

    return before(131, 170, 6), before(170, 135, 8)


def four_readers(w, r):
    """Test the two calendars on the same six measured prefixes."""
    d = run_path(str(HERE.parents[3] / "radar" / "dispatch.py"))
    assert tuple(d["READERS"]) == (77, 106, 50, 71)
    row = d["projection"](w, r)
    a, b, low, _ = row
    assert low[9] == 12
    assert P["read"](w, r) == ((20, 29), (23, 31), (35, 46))
    for u, v, ordinals, expected in (
        (131, 170, (1, 2, 6), (10, 15, 45)),
        (170, 135, (2, 3, 8), (6, 12, 36)),
    ):
        marks = P["marked"](w, r, u, v)
        assert tuple(marks[i - 1][1] + 1 for i in ordinals) == expected
    expected = ((18, 4, 24, 28), (25, 11, 35, 37), (68, 42, 88, 90))
    for (j, i), x in zip(P["TEST"], expected, strict=True):
        assert a[i - 1] == b[j - 1] == x and low[i - 1] == j
    f = [12 * sum(x[:2]) + 30 * sum(x[2:]) for x in expected]
    assert f == [1824, 2592, 6660]
    for inc in (46, 48):
        assert d["minimum"](row, inc, 40, 105, 12, 30) > 0
        ta = [105 + inc * (i - 1) + v for (j, i), v in zip(P["TEST"], f)]
        tb = [40 * j + v for (j, i), v in zip(P["TEST"], f)]
        assert [t - s for t, s in zip(ta, tb)] == (
            [25, 31, 15] if inc == 46 else [25, 33, 25]
        )
        assert (tb[1] - tb[0], tb[2] - tb[1]) == (808, 4268)
        if inc == 46:
            assert (ta[1] - ta[0], ta[2] - ta[1]) == (814, 4252)


def check(size, base):
    masks = Counter()
    raw = Counter()
    results = Counter()
    family = (frozenset(),)
    seen = set()
    for key, w, r, p in trials(size):
        _, mode, k = key
        mask = stops(w, r)
        masks[mode, mask] += 1
        matched = mode in {"plain", "77", "106", "96"} or (
            mode == "168" and "71" in k.split("-")
        )
        assert (mask == "111") == matched
        a, b = PATHS["lengths"](w)
        text = W["letters"](w[170])
        _, bill = W["intervals"](text)
        forecast = 24 if any(PATHS["flags"](w[170])) else 26
        prices = tuple(signed(w))
        raw["equal"] += a == b
        raw["bill"] += bill == b[:2]
        raw["later"] += forecast == b[1]
        raw["signed"] += prices == ((9, 3 * b[1] // 2),) * 2
        if not matched:
            continue
        assert a == b and a[2] == sum(a[:2])
        if size == 10 and key in WITNESSES:
            family = PANEL["support"](w, a, family)
            seen.add(key)
        for area in PANEL["CHOICES"]:
            PANEL["local"](w, a, area)
        PANEL["check_local"](w, a)
        edges = PANEL["timing"](w, r, P["read"](w, r), a)
        existence(w, r, edges, mode)
        if mode == "168" and k == "27-50-71":
            four_readers(w, r)
        report = local_reports(w, r, p)
        if size == 10:
            base[key] = report, w
            assert (
                (prices == ((9, 3 * b[1] // 2),) * 2)
                == (bill == b[:2])
                == (mode in {"plain", "77", "106"})
            )
            assert (forecast != b[1]) == (mode == "96" and "71" in k and "50" in k)
            if mode in {"96", "168"}:
                assert bill in (((5, 25), (5, 26)) if mode == "96" else ((6, 24),))
                assert prices[0] == prices[1]
                assert prices[0][0] == (14 if mode == "96" else 0)
                assert prices[0][1] in {31, 34}
        else:
            old, books = base[key]
            assert report == old and books != w
        results[mode, a[:2]] += 1
    if size == 10:
        assert seen == WITNESSES and set(family) == PANEL["CHOICES"]
        assert raw == {"equal": 62, "bill": 36, "later": 90, "signed": 36}
    assert sum(masks.values()) == 120
    assert results == {
        ("plain", (6, 24)): 3,
        ("plain", (6, 26)): 9,
        ("77", (6, 24)): 12,
        ("106", (6, 24)): 12,
        ("96", (4, 26)): 12,
        ("168", (4, 26)): 9,
    }
    print(size, masks, results, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    base = {}
    check(10, base)
    check(11, base)
