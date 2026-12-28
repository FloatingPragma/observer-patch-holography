"""Decode the single-shot source comparison from the receiving observers' books."""

from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BOOK = runpy.run_path(str(HERE.parent / "read.py"))
RECEIVER = 160
LAST_CREDIT = 82


def local_signature(tape, doors):
    """Use only the first local event and the first 82 confirmed incoming payers."""
    words = bytes.fromhex(tape)
    assert words and all(0 <= word < 6 for word in words)
    peers = sorted(doors)
    incoming = tuple(peers[word - 3] for word in words if word >= 3)
    assert len(incoming) >= LAST_CREDIT
    return words[0] >= 3, incoming[:LAST_CREDIT]


def score():
    data = BOOK["load"](HERE / "books.json.gz")
    menu = BOOK["load"](HERE.parent / "books.json.gz")
    old = BOOK["book"](menu["cases"]["flight/5"]["capture"], menu["rosters"])
    route = BOOK["follow"](old, 1940)
    assert len(route) == 17 and len(set(route)) == 17 and route[-1] == RECEIVER
    assert set(map(int, data["cases"])) == {*route, 1947}

    keys = {}
    for u in (*route, 1947):
        trial = data["cases"][str(u)]
        caps, later = trial["capture"], trial["inquiry"]
        BOOK["prefix"](caps, later)
        edges = BOOK["book"](caps, data["rosters"])
        BOOK["book"](later, data["rosters"])
        expected = [1947, *route] if u == 1947 else route[route.index(u) :]
        assert BOOK["follow"](edges, u) == expected
        assert caps.get("160", "") == ("" if u == RECEIVER else "04")
        keys[u] = local_signature(later["160"], data["rosters"]["160"])
        assert keys[u][0] == (u != RECEIVER)

    dictionary = {keys[u]: u for u in route}
    assert len(dictionary) == len(route)
    assert all(dictionary[keys[u]] == u for u in route)
    # The original calibration allows only the registered places of release.
    assert dictionary[keys[1947]] == 1940
    assert len(set(keys.values())) == 17 and len(keys) == 18
    match = {
        u
        for u, (capture, payers) in keys.items()
        if capture and (payers[67], payers[81]) == (1601, 167)
    }
    assert match == {1940, 1947}
    assert keys[1940][1][:81] == keys[2038][1][:81]
    assert keys[2038][1][81] == 417
    first_difference = {
        (u, v): next(
            i for i, (a, b) in enumerate(zip(keys[u][1], keys[v][1]), 1) if a != b
        )
        for u, v in combinations(route[:-1], 2)
    }
    assert len(first_difference) == 120 and max(first_difference.values()) == 82
    original, upstream = (data["cases"][str(u)] for u in (1940, 1947))
    assert original["inquiry"]["160"] == upstream["inquiry"]["160"]
    assert "1947" not in original["capture"] and upstream["capture"]["1947"] == "00"
    for trial, credit in ((original, 0), (upstream, 1)):
        words = bytes.fromhex(trial["capture"]["1940"])
        first_issue = next(i for i, word in enumerate(words) if word < 3)
        assert sum(word >= 3 for word in words[:first_issue]) == credit
    print(
        "17 enrolled origins identifiable from one local book. "
        "All 120 nonempty route pairs differ by receipt 82."
    )
    print(
        "The 1601 / 167 returns on credits 68 / 82 select 1940. "
        "An upstream release at 1947 reproduces the entire receiving book."
    )


if __name__ == "__main__":
    score()
