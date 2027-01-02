"""Independent replay of signed books, cheapest probes and fixed dictionaries."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
U = run_path(str(HERE.parent / "anywhere.py"))
R, X = U["R"], U["X"]


def complete(hand):
    """Test every cheaper bid multiset. Each unit clears before the next."""
    for k in range(6):
        for p in combinations_with_replacement(range(38), k):
            h = hand.copy()
            for start in (*p, 26):
                a = b = 0
                u = start
                while u != 38:
                    v = R["D"][u][h[u]]
                    h[u] = (h[u] + 1) % 3
                    a += v == 13
                    b += v == 16
                    u = v
            if min(a, b) >= 3:
                return list(p)
    raise AssertionError("No completion within five bids")


def price(h, lane, slots, reports):
    win = complete(h)
    menu = [[], *([v] for v in range(38))]
    if len(win) > 1:
        menu.append(win)
    for bids, books in reports:
        X["trace"](h, slots, lane, [[v] for v in bids + [26]], books)
        paid = [
            sum(x >= 251 for x in bytes.fromhex(books[-1].get(str(v), "")))
            for v in (13, 16)
        ]
        if bids == win:
            assert min(paid) >= 3
        if len(bids) < len(win):
            assert min(paid) < 3
    assert [b for b, _ in reports] == menu
    return win


def bounds(words, costs):
    # With a maximum omission d, any window can start at offset 0..d.
    for cap, d in ((2, 9), (4, 6)):
        answers = {}
        for v, w in words.items():
            if costs[v] > cap:
                continue
            for i in range(d + 1):
                part = w[i : i + 192 - d]
                assert answers.setdefault(part, costs[v]) == costs[v]
    assert words[2][:185] == words[24][:185] and (costs[2], costs[24]) == (3, 2)
    assert words[13][3:185] == words[14][3:185] and (costs[13], costs[14]) == (2, 1)


def transfer():
    for seed, flip, cold, _ in R["archive"]():
        s, h, _ = X["initial"](seed, flip, cold)
        bids = []
        for name in R["SETS"]:
            prep = [R["PAIRS"][seed]["AB".index(c)] for c in name]
            bids.append(complete(X["RUN"](R["D"], s, h, prep)[0]))
        assert [len(b) for b in bids] == [2, 1, 1, 0, 0, 1, 1 if seed == 1744 else 2]
        print("Opening", seed, "priority", flip, "shortest bids", bids)


def check():
    transfer()
    common = {}
    data = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "d374d21733018b0630b48545303a1d8489a0aae6d17dab605b0a37717900b20b"
    )
    dictionary = {w: q for q, group in enumerate(U["check"]()) for w in group}
    for priority, (flip, cold, panel) in zip(
        (False, True), json.loads(data), strict=True
    ):
        assert flip == priority
        slots, h0, l0 = X["initial"](1744, flip, cold)
        words, raw, costs = {}, {}, {}
        phases, wrong, exact = Counter(), [], []
        for u, (prep, setup, (log, pages), reports) in zip(
            range(-1, 38), panel, strict=True
        ):
            assert prep == ([] if u < 0 else [u])
            h, lane = h0, l0
            if prep:
                h, lane, book = X["replay"](h, slots, prep, lane)
                assert [book] == setup
            else:
                assert not setup
            cut = U["piece"](h, lane, "")
            for _ in range(2):
                end, lane = R["replay"](slots, h, lane, 16, {0: 2}, log, pages)
                assert h == end
            bids = price(end, lane, slots, reports)
            costs[u] = len(bids)
            raw[u] = bytes.fromhex(pages["32"])
            w = words[u] = R["signs"](pages, 32)
            assert len(w) == 192
            # Move the insertion from the proved repeat to offset 60 of
            # any window, including the two witnesses one entry shorter.
            assert cut <= 60 and w[cut:70] == w[cut + 12 : 82]
            letter = "".join("-" if x < 251 else "ab"[x - 251] for x in raw[u])
            decoded = [
                dictionary.get(U["mask"](letter[i : i + 34])) for i in range(159)
            ]
            q = 2 - len(bids)
            phase = {"DSS": 0, "DDS": 1, "SDS": 2}.get(R["window"](pages, 32, 96))
            if u in (-1, 34, 37):
                assert phase == q and set(decoded) == {q}
                assert bids == {-1: [7, 14], 34: [14], 37: [7]}[u]
                continue
            if u == 4:
                assert phase == decoded[96] == 1 and bids == [0, 24]
            if u == 14:
                assert phase == decoded[96] == 0 and bids == [7]
            phases[
                len(bids),
                "outside" if phase is None else "hit" if phase == max(0, q) else "miss",
            ] += 1
            if set(decoded) - {None, max(0, q)}:
                wrong.append(u)
            if set(decoded) - {None, q}:
                exact.append(u)
        assert Counter(costs.values()) == {1: 12, 2: 19, 3: 6, 4: 2}
        assert [u for u, k in costs.items() if k == 4] == [21, 28]
        assert [u for u, k in costs.items() if k == 3] == [1, 2, 10, 15, 31, 36]
        assert raw[14][96:130] == raw[-1][96:130]
        assert raw[4][96:130] == raw[34][96:130]
        if not flip:
            assert raw[13][3:185] == raw[14][3:185]
        assert common.setdefault("signs", words) == words
        bounds(words, costs)
        summary = [
            [phases[k, x] for x in ("hit", "miss", "outside")] for k in range(1, 5)
        ]
        assert summary == [[5, 3, 2], [5, 6, 7], [2, 2, 2], [1, 0, 1]], summary
        assert len(wrong) == (14 if flip else 11)
        assert len(exact) == (17 if flip else 15)
        print(
            "priority",
            flip,
            "phase by cost",
            summary,
            "wrong windows on",
            wrong,
            "signed savings",
            exact,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
