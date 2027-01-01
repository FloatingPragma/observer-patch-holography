"""Check 18's work angles, the price at 52 and the transferred clock reports."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, pairwise
import json
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
F = R["F"]
L = run_path(str(HERE.parent / "sky/local.py"))
AXES, PAIRS = L["AXES"], L["PAIRS"]
DIGEST = "37a8470ca48ead67731f0713271f7a5850e02874c01f022abfa86a1301538857"
LOW = {7: 132, 9: 70}
BUDGET = 2880


def measure(sale, priority, start):
    sales = sale["sales"]
    q = BUDGET
    for k, row in sales.items():
        assert row["grant"] == [int(k), start[int(k)], q]
    _, local = L["local"](
        {int(k): v["books"]["18"] for k, v in sales.items()},
        sale["blank"]["18"],
        priority,
        q,
    )
    low, high = L["cosine_band"](local, 0)
    assert 0 < low < high < 1
    band = [degrees(acos(sqrt(c))) for c in (high, low)]
    assert 78.13 - 0.2 < band[0] < band[1] < 78.13 + 0.2
    pairs = [(18, i) for i in AXES] + [(AXES[i], AXES[j]) for i, j in PAIRS]
    raw = [3 * q * L["R"]["squared"](sales, i, j, q) for i, j in pairs]
    assert all(x.denominator == 1 for x in raw)
    errors = [abs(a - b) for a, b in zip(local, raw, strict=True)]
    assert all(e <= limit for e, limit in zip(errors, [2, 2, 2, 4, 4, 4], strict=True))
    gram = [[Q(0)] * 3 for _ in AXES]
    for i in range(3):
        gram[i][i] = raw[i] / (3 * q)
    for k, (i, j) in enumerate(PAIRS):
        gram[i][j] = gram[j][i] = (raw[i] + raw[j] - raw[k + 3]) / (6 * q)
    assert L["P"]["positive"](gram)
    a, b, c = raw[0], raw[2], raw[4]
    cosine = (a + b - c) ** 2 / (4 * a * b)
    assert a + b > c and low <= cosine <= high
    _, residual = L["R"]["comparison"](sales, q)
    worst = max(map(abs, residual))
    assert worst <= 12
    return raw, band, degrees(acos(sqrt(cosine))), worst


def order(panel, prior, paths, roster, words):
    """Pass the last credit along each witnessed chain. Never date a launch."""
    clocks = {int(k): v[2] for k, v in prior["opening"].items()}
    base = {int(k): v[2] + v[3] for k, v in prior["opening"].items()}
    marks = defaultdict(Counter)
    events = []
    reports = {"7": [], "9": []}
    cuts = []
    for i, path in enumerate(paths):
        if i >= 41:
            sale = panel[("first", "last")[i - 41]]
            full = words[i - 40]
            front = sale["prefix"]
            back = sale["blank"]
            assert {
                k: front.get(k, "") + back.get(k, "")
                for k in front.keys() | back.keys()
            } == full
            cut = {
                h: base[h] + len(bytes.fromhex(front.get(str(h), "")))
                for h in (18, *AXES)
            }
            assert cut[18] == (208 if i == 41 else 214)
            assert len(bytes.fromhex(front["18"])) == 1
            assert int(front["18"], 16) == 3 + roster[18][1].index(
                path[path.index(18) - 1]
            )
            cuts.append(cut)
        for a, h in pairwise(path):
            base[a] += 1
            if h == prior["sink"]:
                continue
            base[h] += 1
            clocks[h] += 1
            if h in LOW and clocks[h] >= LOW[h]:
                events.append((h, clocks[h]))
                reports[str(h)].append((clocks[h], a, clocks[a], marks[a][16 - h]))
            marks[h] |= marks[a]
            if h in LOW:
                marks[h][h] = clocks[h]
    for k, rows in panel["reports"].items():
        assert [(t, u, c, m) for t, u, _, c, m in rows] == reports[k]
    return events, cuts


def test_marks(panel, row, donor):
    for h in (7, 9):
        reports = panel["reports"][str(h)]
        credits = [
            e
            for e in R["journal"](row, h)
            if e["kind"] == "credit" and R["tick"](e) >= LOW[h]
        ]
        for (t, _, n, _, _), e in zip(reports, credits, strict=True):
            assert (t, n) == (R["tick"](e), e["contact"][2])
    a, b = ([r[-1] for r in panel["reports"][k]] for k in ("7", "9"))
    assert a == [67, 70, 70, 70, 73, 73, 74, 74, 74, 74 if donor == 33 else 78, 78]
    assert b == [132, 135, 135, 135, 137, 137] + [141 if donor == 33 else 140] * 4


def dates(x, y, offset):
    return {
        (h, i): t
        for h, gaps, origin in ((7, x, 0), (9, y, offset))
        for i, t in enumerate(accumulate(gaps, initial=origin), LOW[h])
    }


def slacks(panel, clock):
    for k, rows in panel["reports"].items():
        h = int(k)
        for t, _, _, _, m in rows:
            if m >= LOW[16 - h]:
                yield clock[h, t] - clock[16 - h, m]


def controls(panel, donor, events):
    assert len(events) == 21 and len(set(events)) == 21

    def gaps(clock):
        return [clock[j] - clock[i] for i, j in pairwise(events)]

    def transfer(e):
        x = [2 + 4 * e, 1, 1, 4 + 4 * e, 1, 3 + 4 * e, 1, 1, 2 + 2 * e, 2 + 2 * e]
        y = [4 + 4 * e, 1, 1, 3 + 4 * e, 1, 4 + 4 * e, 1, 1, 4 + 4 * e]
        return dates(x, y, 2 + 3 * e if donor == 33 else e)

    # Differences are affine in e. Nonnegative at 0, strict at 1.
    for e in (0, 1):
        c = transfer(e)
        assert min(*gaps(c), *slacks(panel, c)) >= e
    # Common earlier dates. Vary only the duration of credit 140 to 141 at 7.
    x = [2, 1, 1, 4, 1, 3, 1, 1, 1 if donor == 33 else 5, 4]
    y = [4, 1, 1, 3, 1, 5, 1, 1, 6]
    shared = dates(x, y, 1)
    assert min(*gaps(shared), *slacks(panel, shared)) > 0
    # Let the two observers change relative gain. Check only witnessed order.
    r = Q(2219030821833, 10**12)

    def polynomial(t):
        return 3 * t**3 + 2 * t**2 - 12 * t - 16

    assert polynomial(r) < 0 < polynomial(r + Q(1, 10**12))
    b, s, u = 4 / r**2, r**2 / 2, 2 + 4 / r - r
    e = Q(1, 10**7)
    x = [1, 1, 1, r + e, u, 1, u, 1, r + e, r + e]
    y = [s + e, r / 2, r / 2, s + 2 * e, s, s, r / 2, r / 2, s]
    if donor == 52:
        y = [b * t for t in y]
    variable = dates(x, y, 3 - s - e / 2 if donor == 33 else 1 - e / 2)
    assert min(slacks(panel, variable)) > 0
    assert max(max(g) / min(g) for g in (x, y)) < Q(22190311, 10**7)


def verify(data, routes):
    raw = decompress((HERE / "sight.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    archive = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    train = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    assert archive.keys() == data.keys()
    results = []
    for label, rows in archive.items():
        p = prior[label]
        roster = {int(k): r for k, r in p["roster"].items()}
        paths = [
            F["R"]["route"](s["grant"][0], s["books"], roster, p["sink"])[0]
            for s in train[label]["train"]["shots"][:40]
        ]
        assert set(rows) == {"33", "52"}
        for donor in (33, 52):
            panel = rows[str(donor)]
            key = f"21-{donor}-1"
            row = data[label][key]
            trial = routes[label][key]
            events, cuts = order(panel, p, paths + trial, roster, row["words"])
            test_marks(panel, row, donor)
            controls(panel, donor, events)
            bid = panel["price"]
            assert set(bid) == {"52", "33", "79", "35"}
            paid = [roster[52][0][v] for v in bytes.fromhex(bid["52"])]
            assert sorted(paid) == [33, 35, 79]
            for h in paid:
                assert bytes.fromhex(bid[str(h)]) == bytes([3 + roster[h][1].index(52)])
            cost = 1 + paid.index(33)
            assert cost == (1 if donor == 33 else 3)
            assert paid[0] == trial[1][4]
            first, ref = [R["entry"](path)[0] for path in trial[1:]]
            assert first == (7 if cost == 1 else 9) and ref == 9
            for name, cut in zip(("first", "last"), cuts, strict=True):
                results.append(measure(panel[name], roster[18][1], cut))
            print(
                label,
                cost,
                "issues at 52, incoming",
                first,
                ref,
                "angle",
                round(results[-2][2], 5) if first == 7 else 0,
            )
    assert len(results) == 12 and max(r[3] for r in results) == 5
    print(
        "7 to 9 interval hull",
        min(r[1][0] for r in results),
        max(r[1][1] for r in results),
    )
    print("72 squared ranges, 36 radial forecasts, 126 reports")


def check():
    R["main"](verify)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
