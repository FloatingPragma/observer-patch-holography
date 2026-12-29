"""Get endpoint clock bounds without assuming a relay turnaround time."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def direct(sites, starts, words):
    events = {}
    for h in (34, 57):
        start = starts[str(h)]
        clock = start["credit"]
        counters = start["counters"].copy()
        for w in bytes.fromhex(words.get(str(h), "")):
            op = w & 7
            counters[op] += 1
            if op < 3:
                payer, payee = h, sites[str(h)]["near"][op]
            else:
                clock += 1
                payer, payee = sites[str(h)]["priority"][op - 3], h
            if {payer, payee} == {34, 57}:
                events.setdefault((payer, counters[op], w >> 3), {})[h] = clock
    assert all(set(stamps) == {34, 57} for stamps in events.values())
    return {
        payer: [
            ([i, payload], ss[57], ss[34])
            for (u, i, payload), ss in sorted(events.items())
            if u == payer
        ]
        for payer in (57, 34)
    }


def limits(trains):
    lower = Fraction(0)
    upper = None
    low_pair = high_pair = None
    for payer, rows in trains.items():
        for first, last in combinations(rows, 2):
            p, q = last[1] - first[1], last[2] - first[2]
            assert min(p, q) >= 0
            bottom = Fraction(p - 1, q + 1)
            if bottom > lower:
                lower = bottom
                low_pair = [payer, first, last]
            if q > 1:
                top = Fraction(p + 1, q - 1)
                if upper is None or top < upper:
                    upper = top
                    high_pair = [payer, first, last]
    floor = Fraction(0)
    if upper is not None and lower > upper:
        _, l0, l1 = low_pair
        _, u0, u1 = high_pair
        p, q = l1[1] - l0[1], l1[2] - l0[2]
        u, v = u1[1] - u0[1], u1[2] - u0[2]
        floor = Fraction((p - 1) * (v - 1) - (u + 1) * (q + 1), q + v)
        assert floor > 0
    return dict(
        variationFloor57=str(floor),
        lower=str(lower),
        upper=str(upper),
        compatible=upper is None or lower <= upper,
        lowerWitness=low_pair,
        upperWitness=high_pair,
    )


def read(ann, cohort):
    sites = load(ann.parents[1] / "books-202-1500.json.gz")["sites"]
    results = {}
    for label, arm in load(HERE / f"{cohort}.json.gz").items():
        decoded = {
            mode: direct(sites, arm["starts"], raw)
            for mode, raw in arm["records"].items()
        }
        row = {}
        burst, metered = (arm["records"][m] for m in ("burst", "metered"))
        assert burst.keys() == metered.keys()
        assert all(
            Counter(bytes.fromhex(burst[h])) == Counter(bytes.fromhex(metered[h]))
            for h in burst
        )
        for mode, trains in decoded.items():
            # All local credits are exact; up to one entire credit may hide phase.
            row[mode] = {
                "counts": {str(h): len(t) for h, t in trains.items()},
                "bounds": limits(trains),
            }
        # Prespecified held test takes the first 8 direct tickets per direction,
        # even if the ordinary clearing subsequently contributes other crossings.
        early = {h: t[:8] for h, t in decoded["burst"].items()}
        for h, t in early.items():
            assert len(t) == 8
            for i, entry in enumerate(t):
                assert entry[0] == [t[0][0][0] + i, 31]
        short = limits(early)
        row["firstEightBurst"] = short
        # Both fully cleared ordinary drives have the same directed issue counts
        # including their exact ordinals. Timing alone can differ.
        assert all(
            [z[0] for z in decoded["burst"][h]] == [z[0] for z in decoded["metered"][h]]
            for h in (34, 57)
        )
        for mode, lag, ratio, expected in (
            ("turn", 0, Fraction(1), ("3/4", "4/3")),
            ("marked", 1, Fraction(1, 2), ("2/5", "8/13")),
        ):
            for home, expected_payers in (
                (57, [34]),
                (34, [57] if lag == 0 else [57, 19]),
            ):
                words = arm["records"][mode][str(home)]
                incoming = [
                    sites[str(home)]["priority"][(w & 7) - 3]
                    for w in bytes.fromhex(words)
                    if w & 7 >= 3
                ]
                assert incoming == expected_payers * 8
            up, down = decoded[mode][57], decoded[mode][34]
            assert len(up) == len(down) == 8
            assert all(
                d[2] - u[2] == lag and d[1] - u[1] == 1
                for u, d in zip(up, down, strict=True)
            )
            for series in (up, down):
                assert (
                    Fraction(series[-1][1] - series[0][1], series[-1][2] - series[0][2])
                    == ratio
                )
            assert (
                row[mode]["bounds"]["lower"],
                row[mode]["bounds"]["upper"],
            ) == expected
            row[mode]["receiverWait"] = lag
            row[mode]["callerWait"] = 1
            row[mode]["firstAndLastTickets"] = {
                str(h): [t[0], t[-1]] for h, t in decoded[mode].items()
            }
        assert all(
            [z[0] for z in decoded["turn"][h]] == [z[0] for z in decoded["marked"][h]]
            for h in (34, 57)
        )
        results[label] = row
    short_exclusions = {
        k for k, v in results.items() if not v["firstEightBurst"]["compatible"]
    }
    ordinary_exceptions = {
        k for k, v in results.items() if v["burst"]["bounds"]["compatible"]
    }
    assert short_exclusions == (set() if cohort == "discovery" else {"1508/6/0"})
    assert ordinary_exceptions == (
        set() if cohort == "discovery" else {"1507/2/0", "1507/4/0", "1508/1/0"}
    )
    assert all(not row["metered"]["bounds"]["compatible"] for row in results.values())
    return results


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--area", type=Path)
    cli.add_argument("--cohort", choices=("discovery", "held"), required=True)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    raw = json.dumps(
        read(ann.resolve(), o.cohort), sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / f"{o.cohort}-readings.json.gz"
    if o.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Checked all 32 native preparations in",
        o.cohort,
        "and both origin-independent directional clock bounds.",
    )
