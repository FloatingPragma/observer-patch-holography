"""Reconstruct the stored-output records, ordinary discharge and matched work prices."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CYCLE = run_path(str(HERE.parent / "read.py"))
OPT = run_path(str(CYCLE["OPTICAL"] / "read.py"))
J, X, B, C, D, R = (CYCLE[k] for k in ("J", "X", "B", "C", "D", "R"))
BANKS = (B, D, R)
N = 4096


def local(record):
    return {int(key): fields.copy() for key, fields in record.items()}


def words(pages):
    return {int(u): bytes.fromhex(raw) for u, raw in pages.items()}


def opening(panel, chart, original, reference, route):
    assert panel["launch"] == original["launch"] == reference["ref"]
    assert route[0] == 1940 and route[-1] == X
    first = local(panel["rows"]["open"]["exposure"]["first"])
    assert (
        set(first)
        == set(chart)
        == (CYCLE["SITES"] | {v for u in BANKS for v in chart[u][0]})
    )
    issued, received = Counter(route[:-1]), Counter(route[1:])
    for u, (stock, hand, deb, cred) in first.items():
        if str(u) in original["first"]:
            saved = original["first"][str(u)].copy()
            saved[0] -= int(u in BANKS)
            assert first[u] == saved
        if str(u) in reference["first"]:
            assert [stock + int(u in BANKS), hand] == reference["first"][str(u)]
        assert (deb, cred) == (issued[u], received[u])
        peers = CYCLE["GRID"]["peers"](u)
        assert all(v is None or peers[k] == v for k, v in enumerate(chart[u][0]))
        assert [v for v in chart[u][1] if v is not None] == sorted(
            v for v in chart[u][1] if v is not None
        )
    for u in (*BANKS, J, X):
        assert chart[u][0] == list(CYCLE["GRID"]["peers"](u))
        for v in chart[u][0]:
            assert chart[v][1].count(u) == 1
    return first


def exposure(panel, mode, first, chart, shots):
    cycles = 0 if mode == "source_off" else N
    assert local(panel["first"]) == first and panel["grants"] == 8 * cycles
    unit, held, retired = defaultdict(bytearray), Counter(), Counter()
    receipts = Counter()
    for shot in shots:
        path = [(u, v) for u, v, *_ in shot["tickets"]]
        for u, v, out, inc, *_ in shot["tickets"]:
            assert chart[u][0][out] == v and chart[v][1][inc - 3] == u
            unit[u].append(out)
            unit[v].append(inc)
        outlet = path[-1][1]
        receipts[outlet] += 1
        ordinal = receipts[outlet]
        if outlet == B:
            assert (ordinal == 2) == ((X, J) in path)
        preserve = (
            outlet == R
            or (outlet == D and mode != "blind")
            or (outlet == B and ordinal == (1 if mode == "shift" else 2))
        )
        (held if preserve else retired)[outlet] += 1
    assert receipts == {B: 3, C: 3, D: 1, R: 1}
    assert words(panel["pages"]) == {
        u: bytes(b) * cycles for u, b in unit.items() if cycles
    }
    assert {int(u): n for u, n in panel["held"].items()} == {
        u: cycles * n for u, n in held.items() if cycles
    }
    assert {int(u): n for u, n in panel["retired"].items()} == {
        u: cycles * n for u, n in retired.items() if cycles
    }
    charged = {u: row.copy() for u, row in first.items()}
    for u, book in unit.items():
        sends = sum(w < 3 for w in book)
        charged[u][2] += cycles * sends
        charged[u][3] += cycles * (len(book) - sends)
        assert sends % 3 == 0
        charged[u][0] += cycles * held[u]
    assert charged == local(panel["charged"])
    assert panel["grants"] == sum(panel["retired"].values()) + sum(
        panel["held"].values()
    )
    return charged


def discharge(panel, chart, funded, amount, keep, opening_lane):
    assert panel["top_up"] == amount and panel["keep_from"] == keep
    cut = {u: row.copy() for u, row in funded.items()}
    cut[D][0] += amount
    if keep is not None:
        assert cut[X][0] == 1
        cut[X][0] -= 1
    assert local(panel["before"]) == cut
    lane = panel["lane"]
    assert lane == opening_lane
    books, seen = defaultdict(bytearray), Counter()
    exits = {v for u in BANKS for v in chart[u][0]}
    assert not exits.intersection(BANKS)
    retired = dict.fromkeys(exits, 0)
    selected = None
    quiet = 0
    while quiet < 2:
        deposits = defaultdict(list)
        for u in BANKS:
            src = cut[u]
            if u % 2 != lane:
                continue
            for _ in range(min(3, src[0] - 1)):
                k = src[1]
                v = chart[u][0][k]
                deposits[v].append(chart[v][1].index(u))
                books[u].append(k)
                src[0] -= 1
                src[1] = (k + 1) % 3
                src[2] += 1
        for v, arrivals in deposits.items():
            assert len(set(arrivals)) == len(arrivals) and v % 2 != lane
            for inlet in sorted(arrivals):
                payer = chart[v][1][inlet]
                books[v].append(3 + inlet)
                cut[v][3] += 1
                seen[payer, v] += 1
                if v == X and payer == keep and seen[payer, v] == 683:
                    assert selected is None
                    selected = [payer, cut[v][3]]
                    cut[v][0] += 1
                else:
                    retired[v] += 1
        lane = 1 - lane
        quiet = 0 if deposits else quiet + 1
    assert (keep in (D, R)) == (selected is not None)
    assert panel["selected"] == selected
    assert panel["closing_lane"] == lane
    assert words(panel["pages"]) == dict(books)
    assert local(panel["after"]) == cut
    assert {int(k): n for k, n in panel["retired"].items()} == retired
    assert sum(row[0] for row in cut.values()) + sum(retired.values()) == (
        sum(row[0] for row in funded.values()) + amount - int(keep is not None)
    )
    for u in BANKS:
        available = funded[u][0] + amount * (u == D)
        outlets = chart[u][0]
        payouts = [seen[u, v] for v in outlets]
        assert sum(payouts) == max(0, available - 1)
        assert cut[u][0] == min(1, available)
        if available == N:
            assert payouts == [1365] * 3
    return cut, lane


def prices(panel, cut, lane, reference):
    roster = {int(u): cols for u, cols in reference["roster"].items()}
    first = {int(u): tuple(row) for u, row in reference["first"].items()}
    start = first | {u: tuple(cut[u][:2]) for u in first.keys() & cut.keys()}
    stock = (start[D][0], start[X][0])
    assert D == OPT["A"] and all(0 <= n <= 1 for n in stock)
    assert start == first | {D: (stock[0], first[D][1]), X: (stock[1], first[X][1])}
    standards = {(0, 0): "none", (0, 1): "X", (1, 0): "A", (1, 1): "optical"}
    historical = reference["rows"][standards[stock]]
    win = (2 - stock[0], 2 - stock[1])
    original = reference["rows"]["optical"]["1/1"]

    def grants(a, x):
        return [
            [D] * a,
            [X] * x,
            [OPT["PROBES"][1]],
            [OPT["M"]],
            [OPT["K"]],
            [OPT["B"], OPT["M"]],
        ]

    target = OPT["trace"](roster, first, grants(1, 1), original, 1)
    assert (
        set(panel)
        == set(historical)
        == {f"{a}/{x}" for a, x in (win, (win[0] - 1, win[1]), (win[0], win[1] - 1))}
    )
    for key, bid in panel.items():
        a, x = map(int, key.split("/"))
        stages = bid["words"]
        assert len(stages) == 6
        prior = historical[key]
        assert stages[: len(prior)] == prior
        for stage in stages:
            CYCLE["OPT"]["scatter"](reference["roster"], stage)
        costs = grants(a, x)
        end = OPT["trace"](roster, start, costs, stages, lane)
        success = OPT["score"](roster, stages)
        assert success == ((a, x) == win)
        assert bid["restored"] == (end == target) == success
        if success:
            assert all(
                OPT["BASE"]["incoming"](roster, u, stages[-1]) == [p]
                for u, p in ((32674317, 32674328), (32676871, 32676868))
            )
            assert sum(map(len, costs)) == 9 - sum(stock)
    return 9 - sum(stock)


def check(row, sense, original, reference, chart):
    route = CYCLE["OPT"]["path_and_doors"](sense)
    first = opening(row, chart, original, reference, route)
    # Two quiet half-visits follow the last flight payment; mounted exposures
    # and escrow don't advance ordinary lane service.
    opening_lane = 1 - (route[-2] % 2)
    shots = original["shots"][:8]
    old = local(original["first"])
    for shot in shots:
        assert CYCLE["purchase"](old, original["charts"], J) == shot
    assert set(row["rows"]) == {"open", "blind", "shift", "source_off"}
    source = row["rows"]["open"]
    job_costs = {}
    for mode, experiment in row["rows"].items():
        panel = experiment["exposure"]
        funded = exposure(panel, mode, first, chart, shots)
        amounts = (0, N - 1, N, N + 1) if mode == "blind" else (0,)
        assert set(experiment["trials"]) == {str(n) for n in amounts}
        for amount in amounts:
            payout = experiment["trials"][str(amount)]
            cut, lane = discharge(payout, chart, funded, amount, None, opening_lane)
            priced = mode != "source_off" and amount in (0, N)
            assert priced == ("price" in payout)
            if priced:
                job_costs[mode, amount] = prices(payout["price"], cut, lane, reference)
            if mode == "blind":
                paid = cut[D][2] - funded[D][2]
                assert paid == max(0, amount - 1)
                if amount == N:
                    assert payout["pages"] == source["trials"]["0"]["pages"]
        if mode != "open":
            assert "target_trials" not in experiment
            continue
        assert set(experiment["target_trials"]) == {str(k) for k in (0, D, R)}
        sampled = {}
        for keep in (0, D, R):
            payout = experiment["target_trials"][str(keep)]
            cut, lane = discharge(payout, chart, funded, 0, keep, opening_lane)
            assert payout["pages"] == experiment["trials"]["0"]["pages"]
            sampled[keep] = prices(payout["price"], cut, lane, reference)
        assert sampled == {0: 8, D: 7, R: 7}
        assert (
            experiment["target_trials"][str(D)]["price"]
            == experiment["target_trials"][str(R)]["price"]
        )
    assert job_costs == {
        ("open", 0): 7,
        ("blind", 0): 8,
        ("blind", N): 7,
        ("shift", 0): 7,
    }
    assert source["trials"]["0"] == row["rows"]["shift"]["trials"]["0"]
    assert source["exposure"] == row["rows"]["shift"]["exposure"]
    # Conditional side-bank budget on the wider corrected bearing of ../bearings:
    # each side photon spends (1+4/13)E of P^-; posit that each distinct
    # exported job represents at least q eV supplied by that bank's photons.
    ordinary = source["trials"]["0"]
    exports = sum(
        ordinary["after"][str(u)][2] - ordinary["before"][str(u)][2] for u in (D, R)
    )
    assert exports == 8190 and exports * Fraction(17, 13) == 10710
    assert Fraction(511_000) / (exports * Fraction(17, 13)) == Fraction(7300, 153)
    # The B extension also needs the selected work at B attributed to the
    # exact backward X→J photons. The shifted B gate has the same payout.
    b_exports = ordinary["after"][str(B)][2] - ordinary["before"][str(B)][2]
    assert b_exports == 4095 and 10710 + 2 * b_exports == 18900
    assert Fraction(511_000) / (2 * b_exports + exports * Fraction(17, 13)) == Fraction(
        730, 27
    )


def main():
    load = CYCLE["load"]
    data = load(HERE / "books.json.gz")
    original = load(HERE.parent / "books.json.gz")
    references = load(CYCLE["OPTICAL"] / "books.json.gz")
    assert set(data) == {"1", "-1"}
    for direction, row in data.items():
        small, large = row["charts"], row["wide_charts"]
        assert small.keys() == large.keys()
        assert {u for u in small if small[u] != large[u]} == {"32670742"}
        assert small["32670742"] == [
            [None if u == 32670741 else u for u in slots] for slots in large["32670742"]
        ]
        for collar in ("charts", "wide_charts"):
            chart = {int(u): cols for u, cols in row[collar].items()}
            check(
                row,
                int(direction),
                original[f"work/{direction}"],
                references[f"{direction}/flight"],
                chart,
            )
        print(
            f"Sense {direction}: 32,768 source admissions, 4,096 retained per open bank; 1,365 payments per outlet and one reserve. Both collars verified."
        )
    print(
        "D and R outlet samples each reduce the restored job at X from eight grants to seven. All underbids, substitution and shifted-gate controls checked."
    )


if __name__ == "__main__":
    assert __debug__
    main()
