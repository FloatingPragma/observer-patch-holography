"""Check dates at 10 and 40 by propagating the latest dated predecessor."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
B, T, W = P["B"], P["T"], P["W"]
DRIFT = "2be4536a8cd9b288ee3351a9095561adb0c37a3249ec0f25b4e6049087c730da"


def dates(books, q):
    # A queue per directed contact matches every payment in order. Each pass
    # visits eight rows, advancing at least one entry unless the order cycles.
    pos = dict.fromkeys(books, 0)
    bound = dict.fromkeys(books, -1)
    pending = defaultdict(deque)
    left = sum(map(len, books.values()))
    k = m = i = peak = 0
    first = None
    while left:
        before = left
        for u, row in books.items():
            while pos[u] < len(row):
                v = row[pos[u]]
                if v > 0:
                    if not pending[v, u]:
                        break
                    bound[u] = max(bound[u], pending[v, u].popleft())
                prior = bound[u]
                if u == 10:
                    if v == 23:
                        k += 1
                        m = 0
                    else:
                        m += 1
                        peak = max(peak, m)
                    assert m <= 23
                    bound[u] = 48 * k + m
                    assert prior < bound[u]
                if u == 40 and v > 0:
                    assert v == 23
                    i += 1
                    if i == 1:
                        first = prior
                    bound[u] = 48 * (i + q) - 24
                    assert prior < bound[u]
                if v < 0:
                    pending[u, -v].append(bound[u])
                pos[u] += 1
                left -= 1
        assert left < before
    assert not any(pending.values())
    return peak, first


def archives():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](P["E"]["SKY"] / "drives.json.gz", T["DRIVES"])
    for row, d in zip(panel, drives, strict=True):
        yield "104", row, d[3]
    for key, *cases in B["F"]["read"]():
        for _, _, *trials in cases:
            for words, _ in trials:
                yield "fronts", key, words
    for name, digest in (*B["PANELS"].values(), ("drift", DRIFT)):
        for key, *cases in W["R"]["read"](HERE / (name + ".json.gz"), digest):
            for _, _, (words, _) in cases:
                yield name, key, words


def reset():
    for key, opening, *_ in W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"]):
        rev = key[0]
        assert opening[2] == list(W["R"]["S"]["START"][1])
        run = W["Replay"](opening, rev, 3, 0, 10, 1).finish()
        for _ in range(6):
            run.stock[10] += 1
            run.finish()
        assert run.hand[23] == 1
        cut = {u: len(b) for u, b in run.words.items()}
        run.stock[10] += 9
        run.finish()
        suffix = [b[cut[u] :].hex() for u, b in run.words.items()]
        w = B["P"]["decode"](suffix, rev)
        assert w[10][3:7] == [23, 0, -3, -23]
        assert w[23][:4] == [10, -10, 10, -38]
        _, first = dates(w, 1)
        assert first == 55 > 24  # 10's eleventh entry precedes 40[1].
        print("reset", rev, "predecessor", first, "unshifted", 24, "shifted", 72)


def check():
    count = Counter()
    seen = set()
    maximum = 0
    for name, key, words in archives():
        rev = key[0]
        count[name] += 1
        trial = rev, tuple(words)
        if trial in seen:
            continue
        seen.add(trial)
        w = B["P"]["decode"](words, rev)
        issues = [-v for v in w[23] if v < 0]
        assert issues and all(v == (40, 10, 38)[i % 3] for i, v in enumerate(issues))
        peak, _ = dates(w, 0)
        maximum = max(maximum, peak)
    assert count == {"104": 288, "fronts": 136, "both": 8, "two": 10, "drift": 16}
    assert all(start[4] == 0 for start in W["R"]["S"]["START"])
    assert (len(seen), maximum) == (86, 17)
    print(count, "distinct inputs", len(seen), "maximum m", maximum)
    reset()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
