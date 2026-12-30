"""Reconstruct A's holdings at the four bilateral marks; check actual matched bids."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SUB = run_path(str(HERE.parent / "read.py"))
OLD = SUB["OLD"]
MARKS = (3, 2, 5, 0)  # physical clock bearings: receive P, issue S, receive S, issue P


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def cycle_prices(level, desc, row):
    disc, _, offset = OLD["LAB"]["LAB"]["chart"](level, 0)
    who = disc.sparse(disc.home)
    raw = bytes.fromhex(row["books"][str(who)])
    low = bytes(w % 8 for w in raw).hex()
    direction = tuple(OLD["READ"]["decode"](disc.home, offset[disc.home], desc, low))
    # The original opening has one resident plus one payable unit where A lives.
    # All actual early payments are counted before the deposited-record prefix.
    stock = 2 + sum((str(who) == v) - (str(who) == u) for u, v, *_ in row["early"])
    starting = stock
    prices, cuts = [], []
    enrolled = 12 if level == 202 else 8
    for date, side in enumerate(direction, 1):
        stock += 1 if side >= 3 else -1
        assert stock >= 1
        if side not in MARKS or (not cuts and side != 3):
            continue
        assert side == MARKS[len(cuts) % 4]
        assert stock <= 13
        cuts.append(date)
        prices.append(13 - stock)
        if len(cuts) == enrolled:
            break
    assert len(prices) == enrolled
    return direction, starting, cuts, prices


def purchased(chart, arm):
    payer = "65180"
    bids = arm["bids"]
    assert (
        len(bids) == 12 and bids == sorted(bids) and set(bids) <= {0, 1} and any(bids)
    )
    seq = bytes.fromhex(arm["books"][payer])
    assert len(seq) == 12 and all(
        v % 8 == (seq[0] % 8 + i) % 3 for i, v in enumerate(seq)
    )
    got = defaultdict(list)
    for k, word in arm["books"].items():
        if k != payer:
            for v in bytes.fromhex(word):
                assert 3 <= v % 8 < 6 and chart[k][1][v % 8 - 3] == int(payer)
                got[int(k)].append(v // 8)
    for door, v in enumerate(chart[payer][0]):
        assert [x // 8 for x in seq if x % 8 == door] == got[v] and len(got[v]) == 4
    return sum(bids)


def ruled_out(profile):
    # If x_j = c + a cos(j theta) + b sin(j theta), consecutive differences
    # y_j must obey y_(j+2) + y_j = r y_(j+1) at a single r=2 cos(theta).
    y = [b - a for a, b in zip(profile, profile[1:])]
    pairs = [(b, a + c) for a, b, c in zip(y, y[1:], y[2:])]
    return any(b == 0 and n != 0 for b, n in pairs) or any(
        b and k and b * m != k * n for b, n in pairs for k, m in pairs
    )


def run():
    raw = load(HERE.parent / "books.json.gz")
    prior = load(HERE.parents[1] / "books.json.gz")
    trials = load(HERE / "books.json.gz")
    assert len(raw) == 8 and set(trials) == {
        f"{d}/{a}" for d in (0, 1) for a in ("first", "opposite")
    }
    expected, counts, rates = {}, Counter(), {}
    for key, rows in raw.items():
        level, _, desc, rev = map(int, key.split("/"))
        groups, _ = SUB["read"](
            level, desc, rows, prior[key]
        )  # includes signed tickets on both contacts
        phase = {}
        for arm, row in rows.items():
            tape, starting, cuts, prices = cycle_prices(level, desc, row)
            counts["all"] += len(prices)
            phase[arm] = prices
            if level != 202 or rev or arm not in ("first", "opposite"):
                continue
            live = trials[f"{desc}/{arm}"]
            ca = "65180"
            assert purchased(live["chart"], live["initial"]) == 13 - starting
            assert len(live["events"]) == 8
            covered = bytes.fromhex(row["books"][ca])
            for cut, p, e in zip(cuts[:8], prices[:8], live["events"], strict=True):
                assert (
                    cut == e["cut"] <= e["end"] and covered[:cut].hex() == e["prefix"]
                )
                assert purchased(live["chart"], e["jobs"]) == p
                # The local incoming/issue group is closed by the next change of sign.
                incoming = tape[cut - 1] >= 3
                assert all((s >= 3) == incoming for s in tape[cut - 1 : e["end"]])
                assert (tape[e["end"]] >= 3) != incoming
                if cut == e["end"]:
                    assert not e["mounted"]
                    counts["ordinary"] += 1
                else:
                    match = 0
                    while (
                        cut - 1 - match >= 0
                        and (tape[cut - 1 - match] >= 3) == incoming
                    ):
                        match += 1
                    seen = []
                    for u, v, s, r, debit, credit in e["mounted"]:
                        assert debit > 0 and credit > 0 and s // 8 == r // 8
                        u, v = int(u), int(v)
                        assert live["chart"][str(u)][0][s % 8] == v
                        # Some preliminary outgoing jobs pay beyond A's three neighbours.
                        if str(v) in live["chart"]:
                            assert live["chart"][str(v)][1][r % 8 - 3] == u
                        if str(u) == ca:
                            seen.append(s)
                        if str(v) == ca:
                            seen.append(r)
                    assert bytes(seen) == covered[cut - match : cut]
                    counts["mounted"] += 1
            if not desc and arm == "first":
                primary = [i for i, w in enumerate(tape) if w == 3]
                periods = [tape[a + 1 : b + 1] for a, b in zip(primary, primary[1:])]
                assert periods[0] == (2, 5, 0, 3) and periods[1] == (
                    4,
                    1,
                    2,
                    5,
                    4,
                    0,
                    1,
                    3,
                )
                assert Counter(periods[1]) - Counter(periods[0]) == Counter(
                    {1: 2, 4: 2}
                )
        profile = tuple(o - f for o, f in zip(phase["opposite"], phase["first"]))
        assert expected.setdefault((level, desc), profile[:8]) == profile[:8]
        assert all(v == profile[i % 8] for i, v in enumerate(profile))
        assert ruled_out(profile[:8])
        contrast = tuple(o - f for o, f in zip(groups["opposite"], groups["first"]))
        assert contrast[:4] == (1, 1, -1, -1)
        rates[level, desc] = profile[:8]
    # The period-eight DFT coefficients are 1/2 times the projection on
    # cos/sin over the first four samples when the next four change sign.
    a, b, c, d = rates[202, 0][:4]
    assert (a, c) == (0, 0)
    for m in (1, 3):
        # For zero even-index samples the odd sine/cosine weights have
        # magnitude 1/sqrt(2). At m=3, their cosine signs reverse.
        cos_part = (b - d) * (1 if m == 1 else -1)
        sin_part = b + d
        peak_squared = Fraction(cos_part**2 + sin_part**2, 8)
        assert peak_squared == Fraction(1, 4)
    # One continuous tone with two quadrature readouts on NON-uniform marks.
    # In sixths of a primary period the phase advances pi/2 per unit.
    times = (0, 2, 4, 5, 6, 8, 10, 11)
    sin = (0, 1, 0, -1)
    cos = (1, 0, -1, 0)
    assert tuple(-sin[t % 4] for t in times) == rates[202, 0]
    assert tuple(cos[t % 4] for t in times[::2]) == (1, 1, -1, -1)
    assert counts == {"all": 320, "ordinary": 24, "mounted": 8}
    print(
        "320 prices from paired books. 24 native purchases after original batches and 8 after matched local prefixes."
    )
    for k, p in sorted(rates.items()):
        print(k, p)
    return rates


if __name__ == "__main__":
    assert __debug__
    run()
