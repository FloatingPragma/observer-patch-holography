"""Recover the held work prices and identify the signed calibration they leave free."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REST = run_path(str(HERE.parent / "read.py"))
OPT = run_path(str(REST["OPT"] / "opened_x_read.py"))
load, trace, incoming = REST["load"], REST["trace"], REST["BASE"]["incoming"]
A, B, M, W, K, PAYEE = (REST[k] for k in ("A", "B", "M", "W", "K", "PAYEE"))
P = REST["PROBES"][1]
N, X = OPT["N"], OPT["X"]


def opening(panel, key):
    return {int(u): tuple(v) for u, v in panel[key].items()}


def full(stocks):
    return sum(n for n, _ in stocks.values())


def funded(stocks, site):
    n, k = stocks[site]
    assert n == 0
    return stocks | {site: (1, k)}


def check_panel(key, row, old):
    assert row["origin"] == {"X": old["ref"], "N": old["diverted"]["ref"]}
    for name, dest in (("X", X), ("N", N)):
        receipt = row["origin"][name]
        assert receipt["last"] == [OPT["B"], A, dest]
        assert receipt["start"] == (1940 if key.endswith("flight") else OPT["B"])
    roster = {int(u): v for u, v in row["roster"].items()}
    blank = opening(row, "matchedOpening")
    nblank = opening(row, "neutralOpening")
    assert blank[X] == blank[N] == (0, 0)
    assert nblank == blank | {A: (1, roster[A][0].index(X))}
    state_x, state_n = funded(blank, X), funded(nblank, N)
    assert row["lead"]["X"] == {}
    assert incoming(roster, X, row["lead"]["N"]) == [A]
    joint = row["joint"]
    common = funded(funded(blank, X), N)
    budgets = {}
    endpoint = None
    grants = [[A], [X], [P], [M], [K], [B, M]]
    canonical = old["rows"]["optical"]["1/1"]
    assert set(joint) == {"N", "X", "blank", "localX", "localN", "both"}
    for arm, stages in joint.items():
        if arm in ("N", "X"):
            start, top = (state_n, [A]) if arm == "N" else (state_x, [N])
            ready, lane = trace(roster, start, [top], [row["lead"][arm]], row["lanes"]["capture"])
        else:
            before, top = row["setup"][arm]
            start, lane = trace(roster, blank, [before], [{}], row["lanes"]["joined"])
            ready, lane = trace(roster, start, [top], [{}], lane)
        assert ready == common
        assert stages == canonical and REST["score"](roster, stages)
        final = trace(roster, ready, grants, stages, lane)
        if endpoint is None:
            endpoint = final
        assert final == endpoint
        for outlet, payer in ((32674317, 32674328), (32676871, 32676868)):
            assert incoming(roster, outlet, stages[-1]) == [payer]
        # Every grant and both sides of each ticket were checked by trace.
        budgets[arm] = full(final[0]) - full(start)
        assert budgets[arm] == len(top) + sum(map(len, grants))
    assert budgets == {"blank": 9, "localX": 8, "localN": 8, "both": 7, "N": 8, "X": 8}

    initial = {"capture": state_n, "direct": funded(nblank, N), "vacant": nblank,
               "sourceOff": opening(row, "sourceOffOpening")}
    prices = {}
    direct_ends = []
    for arm, trials in row["atN"].items():
        win = []
        for label, stages in trials.items():
            bid = int(label)
            grants = [[N] * bid, [P], [M], [K], [B, M]]
            end = trace(roster, initial[arm], grants, stages, row["lanes"][arm])
            heard = incoming(roster, W, *stages[:4])
            paid = incoming(roster, PAYEE, *stages[:4])
            assert heard in ([K], [M, K])
            ok = heard == [M, K]
            assert paid == ([W] if ok else [])
            if ok:
                assert incoming(roster, 32676868, stages[0]) == [N]
                assert incoming(roster, M, stages[0]) == [32676868]
                for outlet, payer in ((32674317, 32674328), (32676871, 32676868)):
                    assert incoming(roster, outlet, stages[-1]) == [payer]
                if arm != "sourceOff":
                    direct_ends.append(end)
                win.append(bid)
        assert len(win) == 1 and {int(k) for k in trials} == {win[0] - 1, win[0]}
        prices[arm] = win[0] + 5
    assert all(end == direct_ends[0] for end in direct_ends) and len(direct_ends) == 3
    assert prices == {"capture": 6, "direct": 6, "sourceOff": 7, "vacant": 7}
    return budgets, prices


def signed_readings(data):
    old = load(OPT["HERE"] / "opened_x.json.gz")
    sites = sorted(OPT["OUT"])
    dose = OPT["DOSE"]
    assert dose == 822
    # The five comparison columns stay fixed when the instrument gains change.
    change = {32674307: 8, 32674317: -1, 32676891: -1, 32676979: 1}
    gain = dict.fromkeys(sites, 0)
    for group, g in zip(OPT["GROUPS"], (3, 3, -3, -4), strict=True):
        gain.update(dict.fromkeys(group, g))
    assert OPT["B"] == 32676891 and gain[OPT["B"]] == 0
    H = OPT["W"]
    assert H == 32676868
    reference = {OPT["T"]: 1, OPT["Z"]: 1, OPT["C"]: 0, OPT["M"]: -2,
                 A: -1, X: -3, N: 0, H: 0}
    shifts = {N: 1, H: 3}
    for case in ("blank", "flight", "last"):
        columns = {}
        for u in reference:
            panel = old["settings"][f"{case}/{u}"]
            assert panel["opening"] == panel["final"]
            columns[u], _ = OPT["batch"](panel, [u] * dose)
        for v in sites:
            assert 3 * columns[A][v] - columns[X][v] - columns[N][v] == dose * int(v == OPT["B"])
            assert 3 * columns[N][v] == columns[A][v] + columns[OPT["Z"]][v] + columns[H][v]
        for u, original in reference.items():
            c = columns[u]
            assert Fraction(sum(gain[v] * c[v] for v in sites), dose) == original
            assert Fraction(sum(change.get(v, 0) * c[v] for v in sites), dose) == shifts.get(u, 0)
    paired = load(OPT["HERE"] / "paired_star.json.gz")["trials"]
    price = OPT["BASE"]["value"]
    optical_t = OPT["T"]
    baseline = gain | reference
    # Under an independently verified integer lift q_N ≡ 0 (mod 3),
    # R_T = 1 + q_N. The two nearest nonzero alternatives are attainable.
    assert [v for v in range(-1, 4) if (v - 1) % 3 == 0] == [1]
    for inc in (-3, 0, 1, 3):
        weights = {u: v + inc * (change | shifts).get(u, 0) for u, v in baseline.items()}
        if abs(inc) == 3:
            assert all((weights[u] - v) % 3 == 0 for u, v in baseline.items())
            assert abs(weights[N]) == abs(weights[X])
        for key, panel in data.items():
            # One original T receipt and one return to B leave T's stock fixed.
            prior = paired[key]
            begin, end = [OPT["J"]["price_panel"](prior["prices"][cut])[optical_t]
                          for cut in ("base", "at_D")]
            retained_t = price(optical_t, end, weights) - price(optical_t, begin, weights)
            assert retained_t == weights[optical_t] - weights[OPT["B"]] == 1 + inc
            if abs(inc) == 3:
                assert retained_t == (-2 if inc < 0 else 4)
            assert weights[N] == retained_t + 3 * weights[A] - weights[X] - weights[optical_t]
            # On the actual N job the entire first grant is N→H→M. M is an
            # outlet of the optical charge survey, before its new work bid.
            roster = {int(u): v for u, v in panel["roster"].items()}
            start = funded(opening(panel, "neutralOpening"), N)
            book = panel["atN"]["capture"]["1"][0]
            end, _ = trace(roster, start, [[N]], [book], panel["lanes"]["capture"])
            differences = [price(u, end[u], weights) - price(u, start[u], weights)
                           for u in (N, H)]
            differences.append(len(incoming(roster, M, book)) * weights[M])
            assert differences == [-2 * inc, -5 * inc, 8 * inc]
            assert sum(differences) == weights[N]
    return {"outlets": len(sites), "dose": dose, "alternativeN": [0, 1, 3]}


def verify():
    data = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    assert set(data) == set(prior) == {f"{s}/{p}" for s in (-1, 1) for p in ("flight", "last")}
    for key, row in data.items():
        budgets, prices = check_panel(key, row, prior[key])
    return {"joint": budgets, "atN": prices, **signed_readings(data)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
