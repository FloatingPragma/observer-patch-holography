"""A paid issue between two matched transfers. Replay from arrival/."""

from collections import Counter
from itertools import permutations
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "spans.py"))
SHA = {
    "bill": "0dac94f67a35b89b2ee55521defb176265fa767298155b2260935a23f74002db",
    "threshold": "aab7e0ff217073e88d25a91901820f58bd4186757efcc1144cc062078dbda279",
    "meter": "0644065265e3ebb0ceffca59f268013ae5dc3fb2386f167c901168f73c4bc861",
}


def read(name):
    data = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(data).hexdigest() == SHA[name]
    return json.loads(data)


def panel():
    cases = {tuple(r[:3]): r for r in read("bill")}
    for row, job in zip(read("threshold"), read("meter"), strict=True):
        item = [*row, job]
        assert cases.setdefault(tuple(row[:3]), item) == item
    assert len(cases) == 434
    return cases.values()


def contexts(x, y3):
    labels = []
    for i, j in sorted(y3.items()):
        # Number of receipts at 23 just before issue i, carried to 40.
        labels.append((j, i - 3 * len(labels)))
        yield i, j, tuple((j - h, labels[-1][1] - z) for h, z in labels[-4:-1])


def witness(x, y, p, a, b, c, B, f, g, choice=None):
    """Positive integer examples. f goes to 23, g to 40."""
    # Scale by 16 to leave room for the other receipts.
    a, b, c, B, f, g = (16 * v for v in (a, b, c, B, f, g))
    D = f + g
    dates3 = {}
    for _, j, key in contexts(x, {s: r for r, u, s in p[7] if u == 4}):
        if choice is None:
            r = (D + c + min(B, D + B - b)) // 2
            assert D + c < r < min(B, D + B - b)
        elif key and key[-1][1] >= 4:
            r = D - 16
        elif choice == 4:
            long = (
                len(key) == 3
                and key[-1] == (4, 3)
                and key[0] in ((12, 7), (12, 8), (15, 9))
            )
            r = D + 48 if long else D + 16
        else:
            assert choice == 3 and B > b
            r = D + c + (B - b) // 2 if key[-1:] == ((4, 3),) else D + 16
        assert 0 < r < B
        dates3[j] = r
    cost = {"20": a, "01": b, "12": c}
    t = [0]
    for j in range(1, len(y)):
        if y[j] == "3":
            delta = dates3[j]
        elif y[j - 1] == "3":
            delta = B - dates3[j - 1]
        else:
            delta = cost[y[j - 1 : j + 1]]
        t.append(t[-1] + delta)
    fixed = {i: t[j] + f for i, u, j in p[4] if u == 7}
    fixed.update({i: t[j] - g for j, u, i in p[7] if u == 4})
    # Each block after 3 consists of optional extra receipts then
    # one, two or three issues. Anchor 0 if present.
    dates = []
    for word in x.split("3")[1:]:
        i = len(dates)
        dates.append(fixed[i])
        work = word.lstrip("45")
        assert work in ("0", "1", "2", "01", "12", "20", "012", "120", "201")
        for _ in range(len(word) - len(work)):
            dates.append(dates[-1] + 1)
        j = len(dates)
        dt = [0]
        for m in range(1, len(work)):
            dt.append(dt[-1] + cost[work[m - 1 : m + 1]])
        start = dates[-1] + 1
        if "0" in work:
            k = work.index("0")
            start = fixed[j + k] - dt[k]
        dates.extend(start + v for v in dt)
    assert len(dates) == len(x) and all(i < j for i, j in zip(dates, dates[1:]))
    assert all(dates[i] == v for i, v in fixed.items())
    for i in range(1, len(x)):
        pair = x[i - 1 : i + 1]
        if all(q < "3" for q in pair):
            assert dates[i] - dates[i - 1] == cost[pair]


def orders():
    raw = decompress((HERE.parents[6] / "relay_work/spans.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "715d50bb3dbef4fab939534f05ced11b2773e15c67a2ce220f37c8c7cbeb8334"
    )
    standard = S["D"]["P"]["slots"](True)[23]
    hit = Counter()
    for order, n, h, _, words in json.loads(raw):
        b = list(map(bytes.fromhex, words))
        b[4] = b[4].translate(
            bytes.maketrans(
                bytes(range(3, 6)), bytes(3 + standard.index(v) for v in order)
            )
        )
        p = S["D"]["routes"](True, b)
        x, y = ("".join(map(str, b[u])) for u in (4, 7))
        arrived = {j: r for r, u, j in p[4] if u == 7}
        left = right = False
        for t, _, i in p[7]:
            if t + 2 >= len(y):
                continue
            assert y[t - 2 : t + 3] == "20312"
            d = x[arrived[t - 2] : i + 1]
            r = x[i : arrived[t + 2] + 1]
            left |= d.endswith("20")
            right |= r.startswith("012")
            assert not d.endswith("120")
        assert left and right == (h >= 2)
        hit[tuple(order), right] += 1
    assert hit == {
        (q, answer): 20 if answer else 8
        for q in permutations((10, 38, 40))
        for answer in (True, False)
    }


def check():
    orders()
    seen = Counter()
    for n, h, j, _, words, (reports, _), (length, bill, _) in panel():
        books = list(map(bytes.fromhex, words))
        p = S["D"]["routes"](True, books)
        # Any path between the two books must visit these direct contacts.
        assert all(v == 4 for _, v, _ in p[7])
        assert all(v != 7 for i, row in enumerate(p) if i != 4 for _, v, _ in row)
        x, y = ("".join(map(str, books[u])) for u in (4, 7))
        assert x.startswith("303135203") and y.startswith("1203120120312")
        x3 = {i: k for i, v, k in p[4] if v == 7}
        y3 = {k: i for i, v, k in p[7] if v == 4}
        assert x3[4] == 8 and y3[7] == 10
        assert reports == [i - 3 * m for m, i in enumerate(sorted(y3))]
        buckets = {}
        for i, t, key in contexts(x, y3):
            assert x[i] == "0" and y[t] == "3"
            block = x[x.rfind("3", 0, i) + 1 :].split("3")[0].lstrip("45")
            buckets.setdefault(key[-2:], set()).add(block)
        if any({"120", "201"} <= bucket for bucket in buckets.values()):
            seen["context"] += 1
        first = x.find("120")
        after = x.find("012")
        if first >= 0:
            t = y3[first + 2]
            assert x[first - 3 : first + 4] == "3451203"
            assert y[t - 2 : t + 3] == "20312"
            assert t - 2 == x3[first - 3] and x3[first + 3] == t + 2
            assert after >= 0
        if after >= 0:
            t = y3[after]
            assert x[after : after + 4] == "0123"
            assert y[t - 2 : t + 3] == "20312" and x3[after + 3] == t + 2
        # Tally the coincidence without telling the predictor either grant.
        if length - 6 * n - 9 - sum(bill) >= 5:
            for i in (10, (14 if length == 19 + 6 * n else 19) + 6 * n):
                span = x[p[4][i - 1][0] : p[4][i + 3][0] + 1]
                assert span == (
                    "5203132303"
                    if i == 10
                    else ("3412345" if length == 19 + 6 * n else "3401345")
                )
        marker = length == 19 + 6 * n and sum(bill) <= 2
        assert marker == (first == 47 + 12 * n)
        if marker:
            assert p[3][7 + 3 * n][0] < length <= p[3][8 + 3 * n][0]
            # Test whether 38's next receipt precedes the contact at 40.
            k = S["B"]["replay"](p)
            # Count 38's receipts in the incoming report at 40 immediately
            # before 40's outgoing issue 2.
            t = y3[first + 2]
            c = sum(i < t - 2 for i, _, _ in p[7])
            seen["prior", k[7][c][3] >= 9 + 3 * n] += 1
        seen[first >= 0, after >= 0] += 1
        for args in ((2, 2, 2, 6, 1, 2), (2, 3, 1, 5, 1, 2), (1, 5, 2, 8, 2, 3)):
            witness(x, y, p, *args)
        witness(x, y, p, 2, 8, 2, 8, 2, 2, 4)
        witness(x, y, p, 2, 8, 2, 9, 2, 2, 3)
    assert seen == Counter(
        {
            (False, True): 246,
            (True, True): 104,
            (False, False): 84,
            ("prior", True): 72,
            "context": 16,
        }
    )
    print(seen)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
