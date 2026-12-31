"""An interval bound from two release orders and a longer clock on the work flight."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import sys

W = run_path(str(Path(__file__).with_name("peer_weight_read.py")))
M, B, Z, P, A, S, C, diff = (W[k] for k in ("M", "B", "Z", "P", "A", "S", "C", "diff"))
PINS = {
    "limit": "0f1667b08ce47294cb192a2f3ddd469e9355b276cb702074363c2d996a2d8611",
    "first_mark": "26dd16b954d51f83f0c459dc0120a874e536919d7b62ff09e05db878261f4297",
    "scale": "1b0fe9b2976ff76a9357cd6a35506d0e48801d687c664bcddc7850d2c0f65a31",
    "carrier": "28795c91f2cf7187364297fd4b75d573b622cc6f9cd2bddcf2bf1dab3f216a62",
    "mix": "8b3a0c93e4b5d87a6cdcf520a2f09c3ca3fe7275d21314f4fa6c1e9ff8a55aab",
}
X, Y = M["X"]
R, END = (46, 31, 1), (16, 7, 1)
FORK, START = (137, 176, 1), (176, 221, 1)
MEET = [7, 29, -7, -29]


def issued(chart, row):
    opening = W["preparation"](chart, row)
    for h, page, cost in row["grants"]:
        assert cost == 1
        if h in opening:
            assert opening[h]+len(bytes.fromhex(row["paid"][str(h)])) == page
    assert all(row["books"][u].startswith(v) for u, v in row["prefix"].items())


def paths(chart, row, start=None, after=()):
    """Keep only attested paths to the common payment. Check all local orders."""
    books = row["books"]
    assert C["entries"](chart, books, 16)[:4] == MEET
    edges = B["histories"](chart, books, set(map(int, books)), after=after)
    graph = P["graph"](edges)
    pairs = [(X, Y), (Y, END), (R, END)]
    if start:
        pairs += [(start, X), (start, R)]
    spans = [S["span"](graph, a, b) for a, b in pairs]
    assert all(t and all(n == 1 for n in t.values()) for t in spans)
    keys = set().union(*spans)
    return spans, [edge for edge in edges if edge[2] in keys]


def bracket(chart, limits, controls):
    """The two strict waits and the shortest return add up to the change."""
    assert set(limits) == {s+"/"+m for s in ("short", "long") for m in ("ordered", "both", "fork")}
    assert set(controls) == {"short", "long"}
    trials = {}
    circuits = []
    grants = [[33, 112, 1], [46, 179, 1]]
    for name in ("long", "short"):
        short = name == "short"
        fork, both, order = (limits[name+"/"+m] for m in ("fork", "both", "ordered"))
        control = controls[name]
        for row in (fork, both, order, control):
            issued(chart, row)
        assert not fork["prefix"] and not both["prefix"]
        assert fork["grants"] == [[137, 49, 1], [221, 14, 1]]
        assert C["entries"](chart, fork["books"], 176)[:4] == [137, 221, -137, -221]
        assert both["paid"] == order["paid"] == control["paid"]
        assert both["grants"] == order["grants"] == (grants if short else grants[::-1])
        assert control["grants"] == grants
        assert control["prefix"] == {"33": "00", "52": "03"}
        if short:
            assert order["prefix"] == {"33": "00", "52": "030005", "79": "0302"}
            after = [(Y, R)]
            assert C["entries"](chart, both["books"], 16)[:3] == [29, -7, 7]
        else:
            assert order["prefix"] == {"46": "01", "31": "04"}
            after = [(R, X)]
            assert both["books"] == order["books"]
        word = C["entries"](chart, control["books"], 16)
        assert word[:3] == ([29, -7, 7] if short else [7, -7, 29])
        spans, panel = paths(chart, fork, FORK)
        circuits.append(panel)
        ordered, _ = paths(chart, order, after=after)
        assert ordered[1:] == spans[1:3]
        trials[name] = spans, ordered

    a, first = trials["short"]
    b, last = trials["long"]
    assert a[1] == b[1] and a[3:] == b[3:]
    assert a[0] == first[0] == last[0]
    change = diff(b[0], a[0])
    # Each fork connects two paths from the very same receipt to the same finish.
    assert A["Calibration"](*circuits).implies(diff(diff(b[2], a[2]), change))
    return a[0], b[0]


def scale(chart, rows):
    """Each run supplies a circuit, with no numerical duration supplied."""
    table = {(1+j+s, j, s) for s in range(5) for j in (range(9) if s < 2 else (0, 8))}
    missed = {(13, 8, 3): [29, -7, 7], (12, 8, 4): [7, -7, 29]}
    assert rows.keys() == {f"{n}/{j}/{s}" for n, j, s in table | missed.keys()}
    parts = defaultdict(dict)
    panels = []
    for key, row in rows.items():
        n, j, s = map(int, key.split("/"))
        issued(chart, row)
        version = 23 + len(bytes.fromhex(row["paid"].get("176", "")))
        assert row["grants"] == [[176, version, 1], [178, 19, 1]] and not row["prefix"]
        assert C["entries"](chart, row["books"], 221)[:4] == [176, 178, -176, -178]
        if (n, j, s) in missed:
            assert C["entries"](chart, row["books"], 16)[:3] == missed[n, j, s]
            continue
        spans, panel = paths(chart, row, START)
        panels.append(panel)
        for label, i, t in zip("TYBLS", (n, 0, j, 0, s), spans, strict=True):
            assert parts[label].setdefault(i, t) == t
    model = A["Calibration"](*panels)
    returns = parts["T"]
    unit = diff(returns[2], returns[1])
    assert returns.keys() == set(range(1, 14)) and not W["boundary"](unit)
    for n, t in returns.items():
        assert model.implies(diff(diff(t, returns[1]), unit, n-1))
    return returns, unit


def reports(chart, books):
    """Ask a new listener only after the parent has reported its payment."""
    available = {79, 110, 83, 147, 188, 184, 145}
    result = {}
    pending = [(79, 52)]
    for h, parent in pending:
        assert h not in result
        heard = M["before"](chart, books, h, parent)
        assert heard[0] == parent
        result[h] = heard
        pending.extend((u, h) for u in heard[1:] if u in available)
    return result


def code(word):
    # Read the branch through 83 separately. A short branch with the
    # same payers at 79 and 110 can save two returns.
    return tuple(sorted((u, v) for u, v in word.items() if u != 83))


def work(chart, rows, series, old, returns, earlier, base):
    # Train only on the meetings. 83's two alternatives come from an older
    # single purchase and the fork with six returns.
    keys = {}
    for key, row in series.items():
        n, j, s = map(int, key.split("/"))
        if n == 1+j+s:
            answer = reports(chart, row["books"])
            if n >= 6:
                assert answer[83] == (110, 114, 56)
            if n >= 6:
                assert keys.setdefault(code(answer), n) == n
    assert set(keys.values()) == set(range(6, 14))
    isolated = P["new_cases"](chart, "separate", M["PIN"])["10/left"]["books"]
    older, previous = M["read"](chart, isolated, M["LEFT"], M["X"], M["left"])
    assert older == 10 and W["read"](chart, old["10"]["books"])[3] == previous
    example = reports(chart, old["10"]["books"])
    assert keys[code(example)] == 6 and example[83] == (110,)
    assert earlier.implies(diff(diff(previous, returns[1]), base, 3))
    saved = diff(returns[6], previous)
    assert len(saved) == 6
    before = W["read"](chart, old["7"]["books"])
    assert before[3] == returns[1]

    # Reconstruct the reading from the local reports before checking the
    # source's whole path, the money and the requested setting.
    def decode(books):
        word = reports(chart, books)
        if 110 not in word:
            assert word == {79: (52,)}
            return 1, False
        if word[110] == (79,):
            return 2, False
        if word[110] == (79, 83):
            return {(110,): 3, (110, 56): 4, (110, 114, 56): 5}[word[83]], False
        assert word[83] in ((110,), (110, 114, 56))
        return keys[code(word)], word[83] == (110,)

    assert decode(old["7"]["books"]) == (1, False)
    assert decode(old["10"]["books"]) == (6, True)
    assert rows.keys() == ({f"full/{n}" for n in range(2, 14)}
                          | {f"cut/{n}" for n in range(7, 14)})
    for name, row in rows.items():
        n, cut = decode(row["books"])
        assert name == f"{'cut' if cut else 'full'}/{n}"
        target = diff(returns[n], saved) if cut else returns[n]
        length = n - 2*cut
        label, route, full, inner = W["read"](chart, row["books"])
        assert route[-1] == 207 and len(route)-1 == 42 + 2*length
        assert inner == target and diff(full, before[2]) == diff(target, returns[1])
        if n >= 6:
            assert label == "10"
        W["mount"](chart, row)
        W["prices"](chart, row, route)



def check():
    chart, area, _, _, records, _ = Z["inputs"]()
    previous, base = M["calibration"](chart, area, records)
    cases = {k: P["new_cases"](chart, k, pin) for k, pin in PINS.items()}
    old = P["new_cases"](chart, "weight", W["WEIGHT"])
    first, third = bracket(chart, cases["limit"], cases["first_mark"])
    returns, unit = scale(chart, cases["scale"])
    assert first == returns[1] and third == returns[3]
    assert previous.implies(diff(unit, base))
    rows = cases["mix"] | {"full/13": cases["carrier"]["work"]}
    work(chart, rows, cases["scale"], old, returns, previous, base)
    print("Two strict waits bracket 13 returns. All 19 mobile trials match, including seven shortenings.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
