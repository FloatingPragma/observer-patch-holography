"""Recover the hidden stock response from two dated counters and two spendable balances."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOBILE = HERE.parents[3]
PANEL = run_path(str(MOBILE / "receipt_phase/panel/read.py"))
OLD = run_path(str(MOBILE / "single_redemption/read.py"))
C, N, T, M, Z, P, W, Y = OLD["CREW"]
OUTLET_O, R, K = (PANEL[key] for key in ("O", "R", "K"))
LINE = set(PANEL["LIFT"]["WORKERS"]["line"])
STANDARDS = "CNTMZPWY"


def bank_balance(row, letter, site):
    bank = row["banks"][letter]
    graph = row["graph"]
    completed = PANEL["read_ticket_book"](bank["spent"], graph)
    assert all(u == site for u, v in completed)
    assert bank["refusal"] == 8
    u, v, op, inc, ordinal, credit = bank["last"]
    assert (u, graph[str(u)][0][op], graph[str(v)][1][inc - 3]) == (site, v, u)
    assert ordinal > 0 and credit > 0
    assert PANEL["read_ticket_book"](bank["replacement"], graph) == {(site, v): 1}
    return sum(completed.values())


def observe(row):
    graph = row["graph"]
    for key, closing in (("setup", 1), ("books", 309)):
        paid = PANEL["read_ticket_book"](row[key], graph)
        assert all(
            count > 0 and u in LINE | {Z, K} and v not in (M, Z)
            for (u, v), count in paid.items()
        )
        for pilot in (K, Z):
            doors = graph[str(pilot)][0]
            assert set(doors).isdisjoint(LINE)
            assert all(paid[pilot, v] == closing for v in doors)
    assert all(set(graph[str(u)][0]).isdisjoint({M, Z}) for u in LINE | {K, Z, M})
    assert all(row["opening"][str(u)][0] == 1 for u in LINE | {K, Z, M})
    return (
        PANEL["records"](row, OUTLET_O, R, K),
        PANEL["records"](row, C, T, Z),
        bank_balance(row, "Z", Z),
        bank_balance(row, "M", M),
    )


def components(o, blank):
    clocks = tuple(
        PANEL["gain"](current, baseline, "line")
        for current, baseline in zip(o[:2], blank[:2], strict=True)
    )
    return (*clocks, o[2] - blank[2], o[3] - blank[3])


def coefficients(primary):
    # Learn just from T and Z unit references, shutter zeros and the two
    # eight-worker full-turn comparisons. P and Y signed values stay withheld.
    t, p, z, m = (primary[c] for c in ("T", "P", "Z", "M"))
    zero = (0, 0, 0, 0)
    assert all(primary[c] == zero for c in ("C", "N", "W"))
    assert t[2:] == p[2:] == (0, 0) and z == (0, 0, 1, 0) and m == (0, 0, 0, 1)
    gamma = F(1)
    delta = -gamma - 1  # C -> M,Z,T with C=0.
    clock, determinant = PANEL["solve"]((t[:2], p[:2]), (1, -gamma))
    assert determinant and clock == (F(-7, 48), F(1, 48))
    return (*clock, gamma, delta)


def dot(row, gains):
    return sum(x * g for x, g in zip(row, gains, strict=True))


def independent_standard():
    receipts, installed = OLD["standards"]()
    counts, _ = OLD["S"]["certify"]()
    for u in (C, N):
        for outlet in OLD["OUT"]:
            assert 3 * counts[u][outlet] == sum(
                counts[v][outlet] for v in OLD["G"]["PEERS"](u)
            )
    priced = {
        u: sum(F(value, 2466) * installed.get(v, 0) for v, value in payments.items())
        for u, payments in counts.items()
    }
    for u, vector in receipts.items():
        assert (
            sum(F(n, 822) * installed.get(v, 0) for v, n in vector.items()) == priced[u]
        )
    return dict(zip(STANDARDS, [priced[u] for u in OLD["CREW"]], strict=True))


def audit(archive, comparison):
    rows = archive["rows"]
    assert archive["tickets"][7][1] == P and archive["tickets"][8][:2] == [P, Y]
    books = {k: observe(row) for k, row in rows.items()}
    rows4 = {
        k: components(record, books["blank-Y" if k.endswith("-Y") else "blank"])
        for k, record in books.items()
    }
    gains = coefficients(rows4)
    reports = {k: dot(row, gains) for k, row in rows4.items()}
    # Source labels and archived benchmark are used to score the blind predictions.
    assert all(reports[k] == comparison[k] for k in STANDARDS)
    expected = {
        "TT": 2,
        "TN": 1,
        "NN": 0,
        "ZZ": 2,
        "ZC": 1,
        "3N": 0,
        "WPZ": 0,
        "3C": 0,
        "MTZ": 0,
        "mixed": -6,
        "caught-P": -1,
        "caught-Y": -3,
        "blank": 0,
        "blank-Y": 0,
    }
    assert all(reports[k] == v for k, v in expected.items())
    assert len(reports) == len(expected) + 8
    for pair in (("Z", "N"), ("M", "W"), ("ZZ", "ZC")):
        a, b = pair
        assert reports[a] != reports[b]
        assert all(rows[a][stage] == rows[b][stage] for stage in ("books", "setup"))
    # The blank graph and the complete cycle force the result on every batch.
    fixture = rows["blank"]
    PANEL["LIFT"]["certify"]("line", fixture)
    for i, counter in enumerate((OUTLET_O, C)):
        h = PANEL["harmonic"]("line", fixture, counter)
        assert h == tuple(rows4[k][i] for k in ("T", "P", "Y", "N"))
        assert not LINE.intersection({N, C, Z, M, W})
    for key in ("caught-P", "caught-Y"):
        assert reports[key] == comparison[key[-1]]
    print(
        "T/N and Z/C held pairs",
        [int(reports[u]) for u in ("TT", "TN", "NN", "ZZ", "ZC")],
        "separate catches",
        [int(reports[u]) for u in ("caught-P", "caught-Y")],
    )
    print(
        "all-eight batch o,j,z,m and signed reading", rows4["mixed"], reports["mixed"]
    )
    return reports


def check_outlets(case, inputs, agreed):
    assert inputs["tickets"] == agreed["tickets"]
    fixed = (F(-7, 48), F(1, 48), 1, -2)
    expected = {33363974: (3, 21, 0, 0), 32670726: (0, 0, 0, 0), OUTLET_O: (0, 0, 0, 0)}
    for address, arm in inputs["rows"].items():
        target = int(address)
        site = T if target == 33363974 else W
        paid = PANEL["read_ticket_book"](arm["payment"], arm["parked"]["graph"])
        u, v, op, inc, d, c = arm["ticket"]
        assert (
            paid == {(site, target): 1} and (u, v) == (site, target) and d > 0 and c > 0
        )
        marks = components(observe(arm["redeemed"]), observe(arm["parked"]))
        assert marks == expected[target] and dot(marks, fixed) == 0
    # This instrument prices the eight internal source pockets. A deposited
    # unit at either external M payee can cause no clock or bank response on
    # this mounting, although those payees each carry −3 on the first instrument.
    chart = agreed["rows"]["blank"]["graph"]
    outside = set(chart[str(M)][0]) - {C}
    _, old = OLD["standards"]()
    assert len(outside) == 2 and all(old[v] == -3 for v in outside)
    assert outside.isdisjoint(LINE | {K, Z, M})
    print(case, "three directly funded outlet deposits: shared 0, W pair 0+0")


def main():
    with gzip.open(HERE / "books.json.gz") as fp:
        archive = json.load(fp)
    assert set(archive) == {"5/1", "6/-1"}
    with gzip.open(HERE / "outlets.json.gz") as stream:
        outlets = json.load(stream)
    assert set(outlets) == set(archive)
    comparison = independent_standard()
    for case, campaign in archive.items():
        print(case)
        audit(campaign, comparison)
        check_outlets(case, outlets[case], campaign)
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "eight-source-spending-meter" and deck["rows"] == [
        "OW-01",
        "OW-12",
    ]
    assert [[v["value"] for v in frame["values"]] for frame in deck["frames"]] == [
        ["2 / 1 / 0", "2 / 1"],
        ["−1 / −3", "−6"],
        ["3 / 21", "0 / 0"],
    ]
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])


if __name__ == "__main__":
    assert __debug__
    main()
