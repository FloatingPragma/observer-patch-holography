"""Score the three independent work outlets and prior-calibrated threshold reports."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "read.py"))
load, paired, incoming = (OLD[k] for k in ("load", "paired", "incoming"))


def check_work(row, rest, r):
    payout, closing, refill = (row["work"][k] for k in ("payout", "closing", "refill"))
    spent = paired(payout, r)
    stops = paired(closing, r)
    extra = paired(refill, r)
    order = (167, 1601, 417)
    assert spent == Counter((160, order[n % 3]) for n in range(max(0, rest - 1)))
    assert stops == Counter((u, v) for u in (162, 320, 1606) for v in r[str(u)])
    for receiver, closer in ((167, 162), (417, 320), (1601, 1606)):
        assert incoming(payout, r, receiver) == [160] * spent[160, receiver]
        assert incoming(closing, r, receiver) == [closer]
    proceeds = 1 if rest == 0 else 2
    assert extra == Counter(
        (160, order[(spent.total() + n) % 3]) for n in range(proceeds)
    )
    return spent.total()


def compare():
    new = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "books.json.gz")["cases"]
    cases, r = new["cases"], new["rosters"]
    origin = parent["flight/0"]["capture"]
    origin_pairs = paired(origin, r)
    assert len(cases) == 12
    prices = {}
    for key, row in cases.items():
        if key in ("flight", "blank"):
            assert row["science"] == (origin if key == "flight" else {})
            level, spread = Q(key == "flight"), Q(0)
            stock_calibration = int(key == "flight")
        else:
            g, s, kind = key.split("/")
            g, payer = int(g), int(s)
            assert (
                g in (6, 13)
                and payer in (167, 417)
                and kind in ("pay", "omit", "deposit")
            )
            expected = origin_pairs.copy()
            expected.update((167, v) for _ in range(g - 1) for v in r["167"])
            expected.update(
                (payer, v) for v in r[str(payer)] if v != 160 or kind == "pay"
            )
            assert paired(row["science"], r) == expected
            tape = [417] + [167] * (g - 1) + ([payer] if kind == "pay" else [])
            assert incoming(row["science"], r, 160) == tape
            stock_calibration = g + int(kind != "omit")
            level, spread = Q(1), Q(0)
            if payer == 417 and kind == "pay":
                # All science books up to and including the second impulse occur
                # verbatim as prefixes of their respective archived full-train books.
                archived = parent[f"flight/{g}"]["science"]
                assert all(archived[u].startswith(w) for u, w in row["science"].items())
                real, _, radius = OLD["moment"](4, g)
                level, spread = 2 + 2 * real, 2 * radius
            if kind != "omit":
                omit = cases[f"{g}/{payer}/omit"]["science"]
                assert all(row["science"][u].startswith(w) for u, w in omit.items())
                delta = paired(row["science"], r) - paired(omit, r)
                assert delta == (
                    Counter({(payer, 160): 1}) if kind == "pay" else Counter()
                )
                if kind == "deposit":
                    assert row["science"] == omit
        prices[key] = check_work(row, stock_calibration, r)
        assert set(row["power"]) == {"5", "6", "99", "101", "399", "400"}
        for c, report in row["power"].items():
            assert OLD["bit"](report, r) == OLD["threshold"](
                level, spread, Q(int(c), 100)
            )
    for g in (6, 13):
        inc = [prices[f"{g}/{p}/pay"] - prices[f"{g}/{p}/omit"] for p in (167, 417)]
        assert inc == [1, 1] and prices[f"{g}/417/deposit"] == prices[f"{g}/417/pay"]
        assert cases[f"{g}/167/pay"]["power"] == cases[f"{g}/417/omit"]["power"]
        assert cases[f"{g}/417/deposit"]["power"] == cases[f"{g}/417/omit"]["power"]
        a, _, e = OLD["moment"](4, g)
        low, high = 2 * (a - e), 2 * (a + e)
        print(
            f"Gap {g}: one extra payout, calibrated power change [{float(1 + low):.9f}, "
            f"{float(1 + high):.9f}], closing energy elsewhere [{float(-high):.9f}, "
            f"{float(-low):.9f}] if the added payment supplies one isolated-impulse energy."
        )
    print(
        "12 cuts, 72 paid power reports, three closed work outlets and refill controls verified."
    )


if __name__ == "__main__":
    compare()
