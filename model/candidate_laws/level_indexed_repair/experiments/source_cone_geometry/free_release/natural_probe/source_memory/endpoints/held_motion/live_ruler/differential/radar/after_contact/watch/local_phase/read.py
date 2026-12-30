"""Identify the independent interior payments and the limits of the preserved microscope."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "read.py"))
load, graph = W["load"], W["graph"]
project = W["LIVE"]["GRAPH"]["project"]
H, R = 258, 316


def paid_chain(parents, pages, chart, old):
    # Follow the first actual issue after each last landing, even if other
    # observers pay before this issue. Every arrival matches its exact payer.
    matched = {p: n for n, preds in parents.items() for p in preds if n[0] != p[0]}
    start = (H, 0)
    sent = []
    land = []
    for h, port, v in old:
        assert start[0] == h
        ix = next(
            i for i, w in enumerate(pages[h][start[1] :], start[1] + 1) if w % 8 < 3
        )
        issue = (h, ix)
        landing = matched[issue]
        assert pages[h][ix - 1] % 8 == port and landing[0] == v == chart[h][0][port]
        assert pages[h][ix - 1] & 8 and pages[v][landing[1] - 1] & 8
        sent.append(issue)
        land.append(landing)
        start = landing
    return sent, land


def strict_check(w, old):
    for pages in (old, w["shots"]["science/4"]["words"]):
        p, t = graph(pages)
        at = [(H, i) for i, b in enumerate(t[H], 1) if b % 8 >= 3]
        lo, _ = project(p, [at[0]])
        _, hi = project(p, [at[3]])
        assert len(hi) == 28 and len(lo.keys() & hi.keys()) - 2 == 23
        if pages is not old:
            assert all(not t[h][i - 1] & 32 for h, i in hi)


def run():
    archive = load(HERE / "marks.json.gz")
    old = load(HERE.parents[1] / "books.json.gz")["cases"]["direct"]["flights"]["258"]
    w = load(HERE.parent / "watch.json.gz")
    source = load(W["SOURCE"] / "late.json.gz")["2"]
    chart = {int(k): v for k, v in source["chart"].items()}
    path, _ = W["MAIN"]["R"]["flight"](old, H, chart, source["sink"])
    path = path[:14]
    strict_check(w, old)
    base = bytes.fromhex(old[str(H)])[:8]
    assert [v % 8 for v in base] == [2, 5, 0, 4, 1, 3, 2, 5]
    strip = bytes(v & 199 for v in range(256))
    held = {"bare": [], "left": [307], "right": [319], "both": [307, 319]}
    for key, shot in archive["shots"].items():
        parents, pages = graph(shot["words"])
        if key == "pilot":
            assert not any(v & 8 for tape in pages.values() for v in tape)
            assert [(chart[R][1][v % 8 - 3], v & 24) for v in pages[R][:2]] == [
                (307, 16),
                (319, 16),
            ]
            assert pages[R][2] % 8 == 0 and chart[R][0][0] == 293
            continue
        sent, land = paid_chain(parents, pages, chart, path)
        a, b = land[1], land[13]
        assert a == (H, 2) and b == (H, 8)
        assert pages[H][:8].translate(strip) == base.translate(strip)
        # Defund either path independently. Verify the paying issues reach
        # 316 from outside the science ancestry, even though the mark itself
        # is subsequently ordered after 316's science receipt.
        later, _ = project(parents, [a])
        _, earlier = project(parents, [b])
        inner = later.keys() & earlier.keys() - {a, b}
        funded = []
        for i, v in enumerate(pages[R], 1):
            mark = (R, i)
            if mark in inner and v % 8 >= 3 and v & 24 == 16:
                peer = chart[R][1][v % 8 - 3]
                (sender,) = [p for p in parents[mark] if p[0] != R]
                assert sender[0] == peer and sender not in later
                assert mark in project(parents, [land[11]])[0]
                assert mark in project(parents, [sent[12]])[1]
                funded.append(peer)
        assert funded == held[key]
        if key == "both":
            prior = w["clocks"][str(R)][1]
            assert pages[R][0] & 24 == 8 and chart[R][1][pages[R][0] % 8 - 3] == 293
            assert [(q % 8, q & 24) for q in pages[R][:6]] == [
                (3, 8),
                (4, 16),
                (5, 16),
                (0, 24),
                (1, 24),
                (2, 24),
            ]
            assert pages[H][1] & 24 == 8 and pages[H][7] & 24 == 24
            pure = [
                (R, j) for j, w in enumerate(pages[R], 1) if w % 8 >= 3 and w & 24 == 16
            ]
            all_credits = [(R, j) for j, w in enumerate(pages[R], 1) if w % 8 >= 3]
            assert W["bound"](parents, pure, [a, b]) == [(0, 1), (2, None)]
            assert W["bound"](parents, all_credits, [a, b]) == [(0, 1), (3, None)]
            print(
                "316 credits at science and pure-pilot receipts",
                prior + 1,
                prior + 2,
                prior + 3,
            )
        print(key, "258 receipts 2049 and 2052, independent in-interval payers", funded)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
