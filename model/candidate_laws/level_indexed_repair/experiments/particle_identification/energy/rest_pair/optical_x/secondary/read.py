"""Rebuild the independent probe, the winning originals and their local dates."""

from collections import deque
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
G = run_path(
    str(HERE.parents[3] / "photon/charged_target/converted_pair/opened_x_read.py")
)
Q, R, X, L, A, P, S = 32676871, 32676866, 32676889, 32676876, 32676894, 102, 97
WITNESSES = (L, 32670739, 32670748, 32670725)
PATH = (Q, R, X, *WITNESSES, R, Q, 32676868, 32674307)


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def replay(row, kind, mode):
    stocks = {int(u): pair[0] for u, pair in row["setup"].items()}
    hand = {int(u): pair[1] for u, pair in row["setup"].items()}
    old = {int(u): bytes.fromhex(w) for u, w in row["earlier"].items()}
    dates = {u: sum((w & 7) >= 3 for w in words) for u, words in old.items()}
    assert all(all(w < 6 for w in words) for words in old.values())
    assert stocks[Q] == 0 and all(n <= 1 for n in stocks.values()) and row["lane"] == 1
    assert stocks[X] == int(kind != "vacant") and row["price"] == [
        2 - stocks[X],
        0,
        G["SLOT"](X, L),
    ]
    if kind in ("flight", "local"):
        assert old[X] == bytes([G["SLOT"](A, X)])
    else:
        assert old[X] == b"" and len(old[P]) == len(old[S]) == 1
    mask = dict.fromkeys(stocks, 0)
    mask.update({R: 1, Q: 2 * int(mode != "one"), L: 4 * int(mode != "open")})
    pages = {}
    event = {int(u): deque(bytes.fromhex(w)) for u, w in row["words"].items()}
    stocks[Q] += 2
    path = [Q]
    while stocks[path[-1]] > 1:
        u = path[-1]
        sent = event[u].popleft()
        assert sent >> 3 == mask[u] and (sent & 7) == hand[u]
        v = G["peers"](u)[hand[u]]
        r = event[v].popleft()
        assert r == (sent & 248) | G["SLOT"](u, v)
        hand[u] = (hand[u] + 1) % 3
        stocks[u] -= 1
        stocks[v] += 1
        dates[v] += 1
        joined = mask[u] | mask[v]
        if joined != mask[v] and joined == 3:
            assert v not in pages
            pages[v] = [v, dates[v]]
        mask[v] = joined
        if v not in pages and u in pages:
            pages[v] = pages[u]
        path.append(v)
    assert all(not w for w in event.values()) and max(stocks.values()) == 1
    assert pages == {int(u): z for u, z in row["pages"].items()}
    assert tuple(path) == (PATH[:3] if kind == "vacant" else PATH)
    return pages


def main():
    data = load(HERE / "books.json.gz")
    original = load(HERE.parent / "books.json.gz")
    assert set(data) == {f"{s}/{m}" for s in (-1, 1) for m in ("guard", "open", "one")}
    for key, survey in data.items():
        sense, mode = key.split("/")
        assert survey["ref"] == original[f"{sense}/flight"]["ref"]
        rows = survey["rows"]
        pages = {k: replay(r, k, mode) for k, r in rows.items()}
        assert (
            rows["flight"]["words"] == rows["direct"]["words"] == rows["local"]["words"]
        )
        for field in ("setup", "lane", "price"):
            assert rows["flight"][field] == rows["direct"][field] == rows["local"][field]
        assert rows["flight"]["pages"] == rows["local"]["pages"]
        for kind in ("flight", "local", "direct"):
            p = pages[kind]
            if mode == "guard":
                assert {u for u, record in p.items() if record[0] == X} == {
                    X,
                    *WITNESSES,
                }
                assert all(
                    p[u] == [X, 1 if kind == "direct" else 2] for u in (X, *WITNESSES)
                )
                assert all(p[u] == [R, 1] for u in (R, Q, 32676868, 32674307))
            if mode == "open":
                assert p[X] == [X, 1 if kind == "direct" else 2]
                assert all(p[u][0] == u for u in WITNESSES)
            if mode == "one":
                assert not p
        for u, auth in pages["flight"].items():
            assert pages["direct"][u][0] == auth[0]

            def oldcredits(k):
                return sum(
                    (w & 7) >= 3
                    for w in bytes.fromhex(rows[k]["earlier"][str(auth[0])])
                )

            assert auth[1] - oldcredits("flight") == pages["direct"][u][1] - oldcredits(
                "direct"
            )
    print(
        "Unmarked 1940 capture, direct grant, and one-link loading give identical ten new payments."
    )
    print(
        "Four remote listeners read X/2, X/1 and X/2 respectively with the guard. R and the terminal retain R/1."
    )
    print(
        "The vacant X absorbs the probe after two payments. With one source bit omitted all pair-3 fields stay empty."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
