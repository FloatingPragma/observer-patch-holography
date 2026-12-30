"""Recover the work and source pages of two returning products from signed books."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
P = run_path(str(BASE / "source_pages/pair_current/read.py"))
G = P["guide"]
S = G["VERTEX"]["standard"]
ARCHIVE = G["load"](S["PAIRED"] / "books.json.gz")
SITES = ARCHIVE["sites"]
PATHS = G["load"](BASE / "shared_analyzer/releases.json.gz")["paths"]
SOURCES = [
    G["load"](BASE / "source_pages" / f"{stem}.json.gz") for stem in ("books", "held")
]
LEFT, RIGHT = SITES[8:10]
M, A, X, V, D = 33360898, 32670734, 33360908, 33363971, 33358352
LFEED, RFEED = SITES[2:4]
MIXED = {"together", "LR", "RL"}
CHOICES = {"left", "right", "none", "LL", "RR", *MIXED}
SOURCE_MODES = {"recorded": "joint", "staggered_L": "ab", "staggered_R": "ba"}


def original(page):
    return None if page is None else [SITES[page[0]], page[1]]


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def check_record(c, chart, key, priority, mode):
    n, axis = map(int, key.split("/"))
    flags = (
        {SITES[axis]: 1, SITES[axis + 3]: 2} | {h: 4 for h in SITES[6:12]}
        if mode != "unmarked"
        else {}
    )
    row = c["source"]
    if mode != "primed":
        source = SOURCES[priority][key]["4/" + SOURCE_MODES.get(mode, "joint")]
        expected = {str(SITES[int(i)]): w for i, (w, p) in source.items()}
        if mode == "unmarked":
            expected = P["bare"](expected)
        assert row["words"] == ({} if mode == "fresh" else expected)
    for cut in ("source", "driven", "final"):
        z = c[cut]
        assert P["origins"](z["words"], chart, flags) == z["pages"]
    assert P["difference"](c["driven"]["words"], row["words"]) == G["tickets"](
        [G["B"], A], chart
    )
    change = P["difference"](c["final"]["words"], c["driven"]["words"])
    return P["bare"](change)


def received(c, chart, station, payer):
    return bool(
        any(
            w >= 3 and chart[str(station)][1][w - 3] == payer
            for w in bytes.fromhex(c.get(str(station), ""))
        )
    )


def limited_panel(rows, chart):
    outside = set().union(*(r.keys() for r in rows.values()))
    for u in outside:
        yes = {rows[o].get(u, "") for o in MIXED}
        no = {rows[o].get(u, "") for o in CHOICES - MIXED}
        assert yes & no
    for order, w in rows.items():
        pair = received(w, chart, V, LEFT), received(w, chart, X, 33360921)
        assert all(pair) == (order in MIXED)


def selected(data, held):
    for key, case in data.items():
        for number, arm in case.items():
            priority = int(number)
            chart = arm["chart"]
            records = arm["cases"]
            modes = (
                set(SOURCE_MODES)
                if held
                else {"recorded", "fresh", "unmarked", "primed"}
            )
            summaries = {}
            for mode in modes:
                local = {}
                for order in {"together"} if mode == "primed" else CHOICES:
                    c = records[f"{mode}/{order}"]
                    w = check_record(c, chart, key, priority, mode)
                    local[order] = w
                    orig = c["source"]["pages"]
                    final = c["final"]["pages"]
                    left, right = orig.get(str(LEFT)), orig.get(str(RIGHT))
                    if mode == "primed":
                        assert c["final"] == records["recorded/together"]["final"]
                        continue
                    left_moving = order in {"left", "LR", "LL"}
                    if order != "none":
                        assert final.get(str(D)) == (left if left_moving else right)
                    x = left if order in MIXED else right if order == "RR" else None
                    assert final.get(str(X)) == x
                    voted = bool(x and x[0] == LFEED)
                    if mode in SOURCE_MODES:
                        assert left and left[0] == LFEED
                        assert voted == (order in MIXED)
                    if mode == "recorded" and order == "together":
                        assert left[0] == LFEED and right[0] == RFEED
                if mode != "primed":
                    limited_panel(local, chart)
                    summaries[mode] = local
            for mode, local in summaries.items():
                assert local == summaries["recorded"]
            flows = summaries["recorded"]
            assert flows["RL"] == flows["together"]
            assert {
                u
                for u in flows["together"]
                if flows["together"][u] != flows["LR"].get(u)
            } == {str(M)}


def complete(data):
    counts = Counter()
    checks = Counter()
    cohorts = set()
    paths = [PATHS[j] + [G["B"], D] for j in (2, 3)]
    assert all(set(p[1:]).isdisjoint(SITES[:12]) and X not in p for p in paths)
    signs = G["VERTEX"]["signed"]["effective_meter"](SITES[:12])
    assert (signs[8], signs[9]) == (1, -1)
    for pr, source_db in enumerate(SOURCES):
        assert set(source_db) == {f"{n}/{a}" for n in range(729) for a in range(3)}
        for key, options in source_db.items():
            for mode, code in SOURCE_MODES.items():
                pages = options["4/" + code]
                axis = int(key.split("/")[1])
                held = {i for i in range(6) if str(i + 6) in pages}
                assert len(held) == 2
                for u, w in pages.items():
                    if int(u) >= 6:
                        assert int(u) in range(6, 12) and len(bytes.fromhex(w[0])) == 1
                left = pages.get("8", [None, None])[1]
                right = pages.get("9", [None, None])[1]
                selected_pair = held == {2, 3}
                actual = mode == "recorded" and P["pair"]["meeting"](pages, axis)
                remote = selected_pair and (left, right) == ([2, 2], [3, 2])
                if remote:
                    assert actual
                counts[pr, mode, "meets"] += actual
                counts[pr, mode, "remote"] += remote
                counts[pr, mode, "two stops"] += selected_pair
                if selected_pair:
                    assert key in data
                if key in data:
                    arm = data[key][str(pr)]
                    chart = arm["chart"]
                    c = arm["cases"][mode + "/together"]
                    w = check_record(c, chart, key, pr, mode)
                    x, d = [c["final"]["pages"].get(str(u)) for u in (X, D)]
                    if selected_pair:
                        for home, payer in [(X, 33360921), (D, 32670729)]:
                            assert str(home) not in c["driven"]["words"]
                            assert len(w[str(home)]) == 2 and received(
                                w, chart, home, payer
                            )
                        assert (x, d) == (original(left), original(right))
                    else:
                        expected = next(
                            (p for p in paths if SITES.index(p[0]) - 6 in held), ()
                        )
                        assert w == G["tickets"](expected, chart) and str(X) not in w
                    assert remote == ((x, d) == ([LFEED, 2], [RFEED, 2]))
                    checks[pr, mode] += 1
                    cohorts.add(tuple(sorted(held)))
                elif not selected_pair:
                    # In the source exposure only the ring and occupied catchers
                    # act. Either sole active surplus must complete its singly
                    # funded path. Replay its measured tickets from the frozen guide.
                    moving = [p for p in paths if SITES.index(p[0]) - 6 in held]
                    assert len(moving) <= 1 and all(X not in p for p in moving)
    assert len(cohorts) == 15 and len(data) == 116
    assert set(checks.values()) == {116}
    assert all(
        counts[pr, "recorded", "remote"] == 10
        and counts[pr, "recorded", "meets"] == 210
        for pr in (0, 1)
    )
    assert all(
        counts[pr, mode, "two stops"] == 102 for pr in (0, 1) for mode in SOURCE_MODES
    )
    print(
        "Remote certificates:",
        [counts[pr, "recorded", "remote"] for pr in (0, 1)],
        "on 6,561 source exposures per priority.",
    )
    print(
        "696 native two-product challenges in the complete-menu test, including every doubly occupied setting."
    )


def verify_prices():
    for table in load("bids.json.gz").values():
        for key, runs in table["cases"].items():
            mode, order = key.split("/")
            expected = {
                X: 1 if order in MIXED | {"RR"} else 2,
                D: 2 if order == "none" else 1,
            }
            assert [r["buyers"] for r in runs] == [[X, D], [D, X]]
            bought = []
            for row in runs:
                issues = {}
                for u, attempts in zip(row["buyers"], row["attempts"], strict=True):
                    assert attempts[:-1] == [[8, {}]] * expected[u]
                    status, words = attempts[-1]
                    v = {X: 32674323, D: 32670729}[u]
                    assert status == 0 and P["bare"](words) == G["tickets"](
                        [u, v], row["chart"]
                    )
                    assert (
                        bytes.fromhex(words[str(u)])[0] // 8
                        == bytes.fromhex(words[str(v)])[0] // 8
                    )
                    issues[u] = words
                bought.append(issues)
            assert bought[0] == bought[1]
    print(
        "Each remote buyer saves one grant. Both purchase orders reproduce the tickets."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    selected({"15/1": load("books.json.gz")}, False)
    h = load("held.json.gz")
    assert len(h) == 20
    selected(h, True)
    complete(load("other_openings.json.gz"))
    verify_prices()
