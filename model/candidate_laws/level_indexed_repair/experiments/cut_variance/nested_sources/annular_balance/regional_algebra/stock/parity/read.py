"""Read two probability variations from the same source journals and clock trains."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from math import prod, log
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
ANNULUS = HERE.parents[2]
NAMES = ("donor", "parity")


def signed_groups(groups, signs):
    """At tilt t each group has mass (size + t * sign sum) / 16."""
    return [(len(group), sum(signs[key] for key in group)) for group in groups]


def prepare(arms, net):
    bits = {}
    for label, book in arms.items():
        balances = {int(h): net(tape) for h, tape in book.items()}
        grant = {h: amount for h, amount in balances.items() if amount}
        assert set(grant.values()) == {1}
        (donor,) = grant.keys() & {0, 3}
        optional = tuple(h in grant for h in (9, 4, 6))
        assert len(grant) == 1 + sum(optional)
        mask = sum(int(b) << j for j, b in enumerate(optional))
        assert label == f"{mask}/{donor}"
        bits[label] = (donor == 3, *optional)
    assert len(set(bits.values())) == len(arms) == 16
    d = {k: 1 if b[0] else -1 for k, b in bits.items()}
    p = {k: 1 if sum(b) % 2 == 0 else -1 for k, b in bits.items()}
    for omitted in range(4):
        marginal = Counter()
        for key, b in bits.items():
            marginal[b[:omitted] + b[omitted + 1 :]] += p[key]
        assert len(marginal) == 8 and all(v == 0 for v in marginal.values())
    assert sum(d.values()) == sum(p.values()) == 0
    return d, p


def region(arms, inside, signs):
    groups = defaultdict(list)
    joint = set()
    for label, raw in arms.items():
        inner = tuple(
            sorted((int(h), v) for h, v in raw.items() if v and int(h) in inside)
        )
        outer = tuple(
            sorted((int(h), v) for h, v in raw.items() if v and int(h) not in inside)
        )
        assert (inner, outer) not in joint
        joint.add((inner, outer))
        groups[inner].append(label)
    assert len(joint) == 16
    tables = [signed_groups(groups.values(), sig) for sig in signs]
    # d is the outside completion count. S' = -sum(signSum * log d)/16.
    powers = [str(prod(Fraction(d) ** (-s) for d, s in table)) for table in tables]
    for table, power in zip(tables, powers):

        def entropy_at(t):
            weights = [(d + t * s) / 16 for d, s in table]
            return -sum(w * log(w) for w in weights)

        step = 1e-4
        numerical = (entropy_at(step) - entropy_at(-step)) / (2 * step)
        assert abs(numerical - log(Fraction(power)) / 16) < 1e-8
    return dict(
        classes=len(groups),
        entropyExp16=dict(zip(NAMES, powers)),
        sameGroupWeightProfile=sorted(tables[0]) == sorted(tables[1]),
        merged=[sorted(v) for v in groups.values() if len(v) > 1],
    )


def clocks(arms, signs, clock_books, sites, direct):
    spans = defaultdict(list)
    full = defaultdict(list)
    for label in arms:
        arm = clock_books[label]
        pair_spans, relative = [], []
        for mode in ("burst", "metered"):
            trains = direct(sites, arm["starts"], arm["records"][mode])
            for payer in (34, 57):
                first = trains[payer][:8]
                assert len(first) == 8
                initial, u, v = first[0]
                assert all(
                    tag == [initial[0] + i, 31] for i, (tag, _, _) in enumerate(first)
                )
                slots = tuple((a - u, b - v) for _, a, b in first)
                pair_spans.extend(slots[-1])
                relative.extend(slots)
        spans[tuple(pair_spans)].append(label)
        full[tuple(relative)].append(label)

    def score(classes):
        return {
            key: tuple(sum(sig[k] for k in group) for sig in signs)
            for key, group in classes.items()
        }

    def verdict(table):
        pairs = list(table.values())
        return dict(
            classes=len(pairs),
            affected=sum(d != 0 or p != 0 for d, p in pairs),
            equal=all(p == d for d, p in pairs),
            opposite=all(p == -d for d, p in pairs),
        )

    small, rich = score(spans), score(full)
    return dict(
        spans=verdict(small),
        relativeStamps=verdict(rich),
        spanCounts=[[list(x), len(spans[x]), *small[x]] for x in sorted(spans)],
    )


def read():
    core = run_path(str(HERE.parent / "read.py"))
    load = core["load"]
    lab = ANNULUS.parents[1]
    geometry = load(lab / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geometry["sites"].items()}
    rim = list(
        run_path(str(lab / "shared" / "measure.py"))["rims"](sites, geometry["sink"])
    )
    banks = load(ANNULUS / "books.json.gz") | load(HERE.parent / "books.json.gz")
    trains = ANNULUS / "shell_transits" / "clock_trains"
    direct = run_path(str(trains / "read.py"))["direct"]
    clocks_raw = load(trains / "discovery.json.gz") | load(trains / "held.json.gz")
    result = {}
    for seed, bank in sorted(banks.items()):
        arms = bank["arms"]
        assert all(set(map(int, book)) <= sites.keys() for book in arms.values())
        signs = prepare(arms, core["net"])
        cuts = {str(k): region(arms, rim[k][0], signs) for k in (3, 4, 5)}
        clock_books = {k: clocks_raw[f"{seed}/{k}"] for k in arms}
        result[seed] = dict(
            cuts=cuts,
            clocks=clocks(arms, signs, clock_books, geometry["sites"], direct),
        )
    assert set(result) == {"1500", "1502", "1507", "1508"}
    assert [
        [row["cuts"][str(k)]["entropyExp16"][name] for k in (3, 4, 5)]
        for row in result.values()
        for name in NAMES
    ] == [
        ["1", "1", "1"],
        ["1", "1", "1"],
        ["256", "1", "1"],
        ["1", "1", "1"],
        ["1/4", "1", "1"],
        ["1", "1", "1"],
        ["4", "1", "1"],
        ["4", "1", "1"],
    ]
    key = result["1508"]["cuts"]["3"]
    assert key["merged"] == [["2/0", "4/0"]] and key["sameGroupWeightProfile"]
    assert key["entropyExp16"] == dict(donor="4", parity="4")
    assert result["1507"]["clocks"]["spans"] == dict(
        classes=6, affected=2, equal=True, opposite=False
    )
    assert result["1508"]["clocks"]["spans"] == dict(
        classes=7, affected=4, equal=False, opposite=True
    )
    assert not result["1507"]["clocks"]["relativeStamps"]["equal"]
    assert not result["1508"]["clocks"]["relativeStamps"]["opposite"]
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = read()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(result, separators=(",", ":"), indent=1) + "\n")
    assert json.loads(path.read_text()) == result
    print(
        "Verified both variations of 64 source histories, 12 interior partitions and 64 clock comparisons."
    )
