"""Give each matched receipt exactly its issuer's date plus a common time d."""
from collections import Counter, defaultdict
from hashlib import sha256
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "two_returns.py"))


def exact(todo, times, sent, incoming, d, strict):
    """Eliminate receipts and propagate bounds between the remaining issues."""
    degree = {x: 0 for x in todo if x not in incoming}
    forward = defaultdict(list)
    pins = {}
    unit = len(todo)+1
    for x, time in times.items():
        root = incoming.get(x, x)
        date = (time - d*int(x in incoming))*unit
        assert pins.setdefault(root, date) == date
    for x in todo:
        u, i = x
        if i == 1:
            continue
        y = (u, i-1)
        a, b = incoming.get(y, y), incoming.get(x, x)
        lower = (int(y in incoming) - int(x in incoming))*d*unit + int(strict)
        forward[a].append((b, lower))
        degree[b] += 1
    order = [x for x in degree if not degree[x]]
    dates = {}
    early = min(pins.values()) - len(todo)*(d*unit+1)
    for x in order:
        bound = dates.get(x, early)
        dates[x] = pins.get(x, bound)
        if dates[x] < bound:
            return False
        for y, lower in forward[x]:
            dates[y] = max(dates.get(y, early), dates[x]+lower)
            degree[y] -= 1
            if not degree[y]:
                order.append(y)
    assert len(order) == len(degree)
    dates.update({y: dates[x]+d*unit for x, y in sent.items()})
    assert all(dates[b]-dates[a] == d*unit for a, b in sent.items())
    assert all(dates[x] == v*unit for x, v in times.items())
    assert all(dates[u, i]-dates[u, i-1] >= strict for u, i in todo if i > 1)
    return dates


def trial(lab, tag, home=None):
    p, h, _, s, x, _, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    books = {int(k): bytes.fromhex(w) for k, w in lab["runs"][tag]["words"].items()}
    sent, receipts = BASE["match"](chart, books)
    latest, incoming, todo = BASE["project"](books, sent, (p, h, x, y))
    direct, turns, _, _ = BASE["turns"](books, latest, incoming, (p, h), 104 if home else 88)
    marks = {}
    if home:
        for u, key in ((x, "xh"), (y, "yh")):
            k = last = 0
            for i, q in zip(receipts[h], home[key][tag], strict=True):
                k += int(incoming[h, i][0] == p)
                if 1 <= k <= 104 and q > last:
                    marks[u, receipts[u][q-1]] = k
                last = q
    else:
        for side in "XY":
            for k, _, _, leaf in BASE["reports"](lab, tag, side, books, sent, receipts, incoming):
                marks[leaf] = k

    def assign(T, phase, d, pin_reports=True):
        shift = phase[1 if p == 662994 else 2] + d - phase[4]
        times = {(u, i): n*T+phase[books[u][i-1]]+int(u == h)*shift
                 for (u, i), n in turns.items()}
        assert all(times[b]-times[a] == d for a, b in direct)
        if pin_reports:
            times.update({leaf: (k-3)*T+phase[4] for leaf, k in marks.items()})
        return exact(todo, times, sent, incoming, d, T > 2)
    return assign, books, sent, incoming, receipts, marks


def comparison(sites, books, sent):
    """The five directed payments that force unequal issue intervals."""
    p, h, d, s, _, f, _ = sites
    u, v = 663003, 662996
    assert [sent[key] for key in ((h, 51), (u, 34), (u, 35), (f, 47), (f, 48))] == [
        (v, 32), (v, 33), (d, 50), (d, 51), (p, 56)]
    for r, n, code, count in ((h, 51, 1, 32), (p, 56, 5, 33)):
        assert books[r][n-1] == code and sum(c < 3 for c in books[r][:n]) == count
    assert books[p][:12] == bytes.fromhex("000102030400010204050001")
    assert sent[p, 3] == (s, 1) and sent[s, 2] == (p, 4)
    for r, i, a, b in ((v, 32, 3, 4), (u, 34, 0, 1), (d, 50, 4, 5),
                       (f, 47, 1, 2), (s, 1, 4, 0)):
        assert books[r][i-1:i+1] == bytes([a, b])


REPORTS = {
    # F to P, F to Y, P receipt, Y receipt, P to H, H receipt. All are operations.
    (662994, "early"): (12, 13, 15, 5, 23, 19),
    (662994, "late"): (161, 159, 185, 53, 192, 186),
    (1728332, "early"): (18, 20, 19, 7, 29, 25),
    (1728332, "late"): (167, 166, 188, 55, 198, 192),
}


def report(lab, tag, home, books, sent, incoming, receipts, marks):
    p, h, _, _, _, f, y = lab["sites"]
    i, j, a, b, end, arrival = REPORTS[p, tag]
    assert (i < j) == (tag == "early")
    assert sent[f, i] == (p, a) and sent[f, j] == (y, b)
    assert sent[p, end] == (h, arrival)
    number = receipts[y].index(b)+1
    assert home["yh"][tag].index(number)+1 == receipts[h].index(arrival)+1
    assert marks[y, b] == sum(incoming[h, n][0] == p for n in receipts[h] if n <= arrival)
    word = books[p][a-1:end]
    assert (word[0], word[-1]) == ((5, 1) if p == 662994 else (3, 2))
    assert word.count(0) == 2
    return word


def check():
    path = HERE / "crossed"
    reader = run_path(str(path / "home.py"))

    def read(file, digest):
        raw = decompress(file.read_bytes())
        assert sha256(raw).hexdigest() == digest
        return json.loads(raw)

    ordinary = read(BASE["LAB"] / "books.json.gz", BASE["SOURCE"]["DIGEST"])
    loaded = read(path / "books.json.gz", reader["READ"]["DIGEST"])
    homes = read(path / "home.json.gz", reader["HOME"])
    ten = (20, (0, 2, 6, 10, 12, 16), 1)
    limits = ((2, (0, 0, 0, 1, 1, 1), 0), (2, (0, 0, 0, 2, 2, 2), 1))
    totals = [0, 0]
    for lab in ordinary:
        for tag in ("free", "F", "Y"):
            assign, books, sent, _, _, marks = trial(lab, tag)
            assert len(marks) == 24
            if lab["sites"][0] == 662994 and tag == "free":
                comparison(lab["sites"], books, sent)
                for settings in reader["GRIDS"]:
                    assert assign(*settings) is False
            for settings in (*limits, ten):
                assert assign(*settings)
            totals[0] += len(sent)
    for lab, home in zip(loaded, homes, strict=True):
        words = {}
        for tag in ("early", "late", "split"):
            assign, books, sent, incoming, receipts, marks = trial(lab, tag, home)
            totals[1] += len(sent)
            assert assign(*ten, pin_reports=False)
            if tag != "split":
                words[tag] = report(lab, tag, home, books, sent, incoming, receipts, marks)
        if lab["sites"][0] == 1728332:
            assert Counter(words["early"]) == Counter(words["late"])
    return tuple(totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
