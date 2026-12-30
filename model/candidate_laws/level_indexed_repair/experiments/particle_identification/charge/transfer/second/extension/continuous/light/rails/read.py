"""Pair the optical release, price the apparatus and replay the inquiry from local quotes."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "read.py"))
Y, IN, sources, rail = (lab[k] for k in ("Y", "IN", "S", "RAILS"))
chart, incoming, load = (lab[k] for k in ("chart", "incoming", "load"))
PREV, FORK = lab["GUIDE"][-2:]
A, L, D = rail[0]
C, R, _ = rail[1]
POS, NEG, ZERO = lab["OUTS"]
local = {"near0": [L, D, Y], "near1": [R, D, Y], "inlet": [D, Y]}


def word(cuts, u):
    return bytes.fromhex("".join(cut.get(str(u), "") for cut in cuts))


def directions(cuts):
    return "".join("I" if w < 3 else "R" for w in word(cuts, Y))


def payers(cuts, u):
    return [incoming(u)[w - 3] for w in word(cuts, u) if w >= 3]


def decode(cuts):
    # Six outcomes using the same three clocks and no service boundaries.
    p = payers(cuts, POS)[:4]
    z = payers(cuts, ZERO)[0]
    assert p in ([Y] * 4, [Y] * 3 + [32674335]) and z in (32674309, 33360903)
    signs = {(32674335, 32674309): 1, (Y, 32674309): -1, (Y, 33360903): 0}
    return signs[p[-1], z], directions(cuts)[15]


def replay(landing, n, cuts):
    stock = Counter({u: b for u, (b, h) in landing.items()})
    door = {u: h for u, (b, h) in landing.items()}
    assert stock[Y] == 2 and sum(k > 1 for k in stock.values()) == 1
    stock[Y] += n
    lane = Y % 2
    for cut in cuts:
        active = [u for u, k in stock.items() if k > 1]
        assert active
        if all(u % 2 != lane for u in active):
            lane ^= 1
        issues = defaultdict(list)
        owed = defaultdict(list)
        for u in active:
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                side = door[u]
                v = chart(u)[side]
                assert v % 2 != lane and u in incoming(v)
                issues[u].append(side)
                owed[v].append(u)
                door[u] = (side + 1) % 3
                stock[u] -= 1
        for v, senders in owed.items():
            stock[v] += len(senders)
            issues[v].extend(sorted(3 + incoming(v).index(u) for u in senders))
        assert cut == {str(u): bytes(row).hex() for u, row in issues.items()}
        lane ^= 1
    assert max(stock.values()) == 1


def prices(original, roster, case, turn, r, mode, source, lead):
    base = f"{turn}/{r}/shot"
    label = f"{IN}/{source}"
    fill, catch, response = original["rows"][f"{base}/{label}"]
    assert (case["fill"], case["catch"]) == (fill, catch)
    setup, flight = ([IN], lab["reference"](source))
    assert not {POS, ZERO}.intersection(setup + flight + lead)
    before, after = case["prices"]
    ready = lab["priced"](before, roster, setup, flight)
    landed = lab["priced"](after, roster, setup, flight, lead)
    expected = lab["target"](original, label)[1]
    for i, arm in enumerate(rail):
        for u, v in zip(arm, arm[1:] + [Y]):
            expected[u] = 1, chart(u).index(v) if i == r or mode != "original" else 0
    expected[PREV] = 1, chart(PREV).index(FORK)
    expected[FORK] = 1, chart(FORK).index(rail[r][0])
    expected[32674317] = expected[32676882] = (0, 0)
    assert expected == ready and len(ready) == 40
    for u, v in zip(lead, lead[1:]):
        if u in ready:
            b, k = expected[u]
            assert b == 1 and chart(u)[k] == v
            expected[u] = 1, (k + 1) % 3
    expected[Y] = 2, chart(Y).index(IN)
    assert expected == landed
    assert lab["changes"](ready, landed) == (
        {} if mode in local else {FORK: r + 1, rail[r][0]: 2 - r}
    )
    assert len(case["queries"]) == 10
    for n, cuts in enumerate(case["queries"]):
        replay(landed, n, cuts)
    # Zero extra funding must reproduce the entire unperturbed tail.
    plain = case["queries"][0]
    tail = {k: word(plain, int(k)).hex() for cut in plain for k in cut}
    tail[str(Y)] = bytes([3 + incoming(Y).index(D)]).hex() + tail[str(Y)]
    assert tail == response
    return ready, landed


def compare(trials):
    # A strict prefix gives no decision without a silence or clearance cue.
    for n in range(10):
        resolvable = []
        for i in range(3):
            a, b = [directions(trials["original", r, i][n]) for r in (0, 1)]
            resolvable.append(any(x != y for x, y in zip(a, b)))
            if n == 9:
                assert a[:15] == b[:15] and (a[15], b[15]) == ("I", "R")
        assert all(resolvable) == (n == 9)
    for i in range(3):
        for r in (0, 1):
            true = trials["aligned", r, i]
            near = trials[f"near{r}", i]
            assert directions(true[4])[6] == ("IR" if i == 0 else "RI")[r]
            assert word(true[4], Y) == word(near[4], Y)
            a, b = true[9], near[9]
            # Entire decision prefixes, including interspersed issues.
            assert word(a, POS) == word(b, POS)
            assert word(a, ZERO)[:1] == word(b, ZERO)[:1]
            assert word(a, Y)[:16] == word(b, Y)[:16]
            if r == 0 and i == 1:
                assert all(word(a, u) == word(b, u) for u in (Y, POS, ZERO))
            if r == 0 and i != 1:
                assert word(a, Y)[:17] == word(b, Y)[:17]
                assert directions(a)[17] != directions(b)[17]
            # A fresh payment reaches beyond the final inlet.
            assert word(b[:1], Y) == bytes([1, 2, 0]) and chart(Y)[2] == D
            assert chart(D)[word(b[1:2], D)[0]] == R
            assert chart(R)[word(b[2:3], R)[0]] == (D, 32676864)[r]
        left, right = (trials[f"near{r}", i][9] for r in range(2))
        assert left[:2] == right[:2] and left[2] != right[2]


def main():
    lab["main"]()
    original = load(HERE.parent / "books.json.gz")
    archive = load(HERE / "books.json.gz")
    roster = archive["roster"]
    for key, (near, order) in roster.items():
        assert tuple(near) == chart(int(key)) and tuple(order) == incoming(int(key))
    assert len(archive["cases"]) == 33 and len(archive["heads"]) == 11
    by_case = {}
    common = {}
    relays = {}
    for turn in (1, -1):
        for r in (0, 1):
            modes = ["original", "aligned"]
            if (turn, r) == (1, 0):
                modes.extend(local)
            for mode in modes:
                key = f"{turn}/{r}/{mode}"
                lead = (
                    local[mode] if mode in local else lab["incident"](turn, r, "shot")
                )
                assert lab["route"](archive["heads"][key], lead[0]) == lead
                for i, source in enumerate(sources):
                    case = archive["cases"][f"{key}/{source}"]
                    ready, landed = prices(
                        original, roster, case, turn, r, mode, source, lead
                    )
                    if mode in local or (mode == "aligned" and r == 0):
                        assert common.setdefault(i, ready) == ready
                    if mode in local:
                        relays[mode, i] = landed
                    rows = case["queries"]
                    if mode not in local:
                        assert by_case.setdefault((mode, r, i), rows) == rows
                    else:
                        by_case[mode, i] = rows
                    expected = (
                        "I" if mode == "near0" or (mode not in local and not r) else "R"
                    )
                    assert decode(rows[9]) == ((1, -1, 0)[i], expected)
    for i in range(3):
        a, b = relays["near0", i], relays["near1", i]
        assert {u for u in a if a[u] != b[u]} == {L, R}
        assert all(a[u][0] == b[u][0] for u in a)
        assert all(u not in chart(Y) for u in (L, R))
    compare(by_case)
    print(
        "330 queries verified. Three catch readings and two rail readings on the same run."
    )
    print("The last two contacts suffice to reproduce all three decision prefixes.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
