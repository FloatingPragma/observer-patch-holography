"""Read the clocks and all bilateral tickets; test a single equal-rate, fixed-transit account."""

from collections import Counter
from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "clock_read.py"))
M = OPT["M"]


def admit_times(fixed, order):
    seq = tuple(TopologicalSorter(order).static_order())
    epsilon = Fraction(1, 64 * (len(seq) + 1))
    dates = {}
    for node in seq:
        low = max((dates[p] + epsilon for p in order[node]), default=Fraction(-100))
        t = fixed.get(node, low)
        if t < low:
            return False
        dates[node] = t
    return True


def summary(x, chart, name, turns=16):
    arm, prog = name.split("/")
    b, c, e, de, dc, sham = x["homes"]
    assert [h % 1000000 for h in x["homes"]] == [
        25,
        788037,
        788038,
        788033,
        788060,
        788046,
    ]
    worlds = x["windows"]
    prior = worlds["before_switch"]
    after = worlds["after_switch"]
    assert (prior["E"], prior["C"]) == (after["E"], after["C"]) == ("0303", "0505")
    expected = 1 if arm in ("late", "early") else 2
    events, tickets, order = OPT["books"](x["prior"], x["words"], chart)
    assert str(b) not in x["words"] and str(sham) not in x["words"]
    for check, cost in (
        (x["original_bids"], 1 if arm == "early" else 2),
        (prior["source_bids"], 1 if arm == "early" else 2),
        (after["source_bids"], expected),
        (x["final_bids"], expected),
    ):
        assert [len(v) - 1 for v in check] == [2, cost]
        assert all(not p for p in check[1][:-1])
        assert M["flight"](c, check[1][-1], chart) == [c, e]
    everyone = {}
    stamps = {e: [], c: []}
    by_payer = Counter()
    for phase, p, q, i, j in x["retired"] + x["science"]:
        assert tickets[p, i] == (q, j) and (p, i) not in everyone
        everyone[p, i] = phase
        if phase == "clock":
            assert p in (de, dc)
            by_payer[p, q] += 1
            if (p, q) in ((de, e), (dc, c)):
                stamps[q].append((q, j))
        elif phase.startswith(("request", "second", "reset")):
            assert p == (c if phase.startswith("reset") else e)
    assert tickets.keys() == everyone.keys()
    for motor, paid in zip((de, dc), x["turns"], strict=True):
        assert paid == turns and all(
            by_payer[motor, tap] == paid for tap in chart[str(motor)]["doors"]
        )
    for h in stamps:
        stamps[h].sort()
    if prog == "idle":
        assert not x["science"] and set(everyone.values()) == {"clock"}
        return None
    assert "withdraw" in worlds and "reset" in worlds
    episodes = ("", "2") if prog == "paired" else ("",)
    assert {key for key, *_ in x["science"]} == {
        s + t for t in episodes for s in ("request", "second", "reply")
    }
    assert len(x["science"]) == 3 * len(episodes)
    signal = {phase: ((p, i), (q, j)) for phase, p, q, i, j in x["science"]}
    for t in episodes:
        assert (
            signal["request" + t][0][0]
            == signal["second" + t][0][0]
            == signal["reply" + t][1][0]
            == e
        )
        assert (
            signal["request" + t][1][0]
            == signal["second" + t][1][0]
            == signal["reply" + t][0][0]
            == c
        )
    if prog != "plain":
        assert events[signal["request"][0]] // 8 & 24 == 8
        assert events[signal["reply"][0]] // 8 & 24 == 24
    else:
        assert not any(v // 8 & 24 for v in events.values())
    assert all(
        x["windows"][g + t]["source_bids"][1][:-1] == [{}] * expected
        for g in ("withdraw", "reset")
        for t in episodes
    )
    assert all(
        M["flight"](c, worlds["reset" + t]["source_bids"][1][-1], chart) == [c, e]
        for t in episodes
    )
    z = {"twelve": 12, "long": 303}.get(prog, 9)
    observed = {}
    for phase, ends in signal.items():
        marks = tuple(sum(m < n for m in stamps[n[0]]) for n in ends)
        assert all(
            stamps[n[0]][nmark - 1] < n < stamps[n[0]][nmark]
            for n, nmark in zip(ends, marks, strict=True)
        )
        observed[phase] = marks
    a = 4 if expected == 1 else z + 1
    for t in episodes:
        lag = 300 if t else 0
        for g, k in (("request", 3), ("second", z), ("reply", a)):
            assert observed[g + t] == (k + lag, k + lag)
        first = signal["request" + t]
        second = signal["second" + t]
        reply = signal["reply" + t]
        assert (first[1][1] < reply[0][1] < second[1][1]) == (expected == 1)
    # Check the budget at the actual withdrawal's version using only C's signed book.
    endings = {worlds["reset" + t]["version"] for t in episodes}
    withdrawals = {worlds["withdraw" + t]["version"] for t in episodes}
    ledger = bytes.fromhex(x["words"][str(c)])
    balance = int(expected == 1)
    retired_here = {j for phase, p, q, i, j in x["retired"] if q == c}
    for ver, entry in enumerate(ledger[: max(endings)], 1):
        if ver - 1 in withdrawals:
            balance += 3
        balance += 1 if entry % 8 >= 3 else -1
        if ver in retired_here:
            balance -= 1
        if ver in withdrawals | endings:
            assert balance >= 1
            balance -= 1
            assert balance == int(expected == 1)
    assert balance == int(expected == 1)
    return observed, signal, stamps, order


def fits(measure, offset, outphase, inphase, transit, post_rate=Fraction(1)):
    obs, signal, marks, order = measure
    e = signal["request"][0][0]
    fixed = {
        n: Fraction(i) + (0 if h == e else offset + (post_rate - 1) * max(0, i - 2))
        for h, group in marks.items()
        for i, n in enumerate(group, 1)
    }
    for phase, (payer, receiver) in signal.items():
        count = obs[phase][0]
        t = Fraction(count) + (inphase if phase.startswith("reply") else outphase)
        fixed[payer] = t
        fixed[receiver] = t + transit
    return admit_times(fixed, order)


def main():
    d = M["load"](HERE / "books.json.gz")
    assert d["14"]["trials"] == d["18"]["trials"]
    historic = M["load"](HERE.parent / "echo.json.gz")
    for width, table in d.items():
        # The quiet source toggle gives identical complete exterior traffic and marks on both old echoes.
        alt = historic[width]["trials"]
        for r in ("5", "8"):
            blank = alt["blank"]["continuation"][r]["cases"]
            direct = alt["direct"]["continuation"][r]["cases"]
            for name in blank:
                for field in ("prior", "words", "retired", "science_path"):
                    assert blank[name][field] == direct[name][field]
        assert not table["trials"]["C3"]["continuation"]
        cases = (
            table["trials"]["blank"]["continuation"]
            | table["trials"]["direct"]["continuation"]
        )
        material = []
        for name, x in cases.items():
            measured = summary(x, table["roster"], name)
            if measured is not None:
                material.append((name, measured))
                if width == "14":
                    print(
                        name,
                        "local marks before outward and return tickets",
                        measured[0],
                    )
        for prog in ("nine", "twelve", "plain", "idle"):
            for a, b in (("vacant", "sham"), ("late", "early")):
                for fld in ("science", "retired", "words", "prior"):
                    assert cases[f"{a}/{prog}"][fld] == cases[f"{b}/{prog}"][fld]
        witness = (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1, 8))
        for rate in (Fraction(127, 128), Fraction(1), Fraction(129, 128)):
            for name, m in material:
                occupied = name.split("/")[0] in ("early", "late")
                assert fits(m, *witness, rate if occupied else Fraction(1))
    print(
        "Joint equal-rate witness: integer marks, outward issues at 1/4, inward issues at 1/2, both transits 1/8."
    )
    print(
        "The same transits fit occupied C at 127/128 or 129/128 of E's period after the second mark; vacant and sham remain at 1."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    main()
