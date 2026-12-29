"""Decode prior receipts, paid witness messages and actual grants independently."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
STOCK = HERE.parents[1]
MODES = ("primary", "offset", "partition", "held")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def events(raw, h, counts, sites):
    page = sum(counts)
    credit = sum(counts[3:])
    for word in bytes.fromhex(raw):
        op = word & 7
        assert op < 6
        counts[op] += 1
        page += 1
        issues = op < 3
        if issues:
            u, v = h, sites[h]["near"][op]
        else:
            u, v = sites[h]["priority"][op - 3], h
            credit += 1
        yield issues, (u, v, counts[op], word >> 3), page, credit, op


def opening(data, sites):
    receipts, sent = {}, {}
    for name, raw in data["prior"].items():
        h = int(name)
        for issue, ticket, page, credit, op in events(raw, h, [0] * 6, sites):
            if ticket[1] == 12:
                if issue:
                    sent[ticket] = (page, credit)
                else:
                    receipts[credit] = (ticket, page, op - 3)
    anchors = []
    for n in range(1, 258):
        t, page, slot = receipts[n]
        anchors.append(
            dict(
                ticket=list(t),
                selectorPage=page,
                selectorCredit=n,
                payerPage=sent[t][0],
                payerCredit=sent[t][1],
                slot=slot,
            )
        )
    assert all(
        x["selectorPage"] < y["selectorPage"] for x, y in zip(anchors, anchors[1:])
    )
    return anchors


def bilateral(raw, starts, sites, sink):
    balances = Counter()
    outs, ins = set(), set()
    local = {}
    for name, tape in raw.items():
        h = int(name)
        book = list(events(tape, h, starts[name].copy(), sites))
        local[h] = book
        for issue, ticket, *_ in book:
            balances[h] += 1 if issue else -1
            if ticket[1] == sink:
                assert issue
                continue
            side = outs if issue else ins
            assert ticket not in side
            side.add(ticket)
    assert outs == ins
    return local, {h: w for h, w in balances.items() if w}


def run():
    data = load(HERE / "books.json.gz")
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in geo["sites"].items()}
    old = load(STOCK / "parity/fresh/books.json.gz")["1525"]["arms"]
    witness = data["witness"]
    closer = data["closer"]
    assert sites[12]["near"][0] == witness
    assert next(h for h in sites[witness]["near"] if h != 12) == closer
    assert set(data["prior"]) == {str(h) for h in [12, *sites[12]["near"]]}
    prior = opening(data, sites)
    rooms = list(run_path(str(CUT / "shared/measure.py"))["rims"](sites, geo["sink"]))
    # Identify each interior word class among the earlier complete source books.
    # This comparison is downstream of all acquisitions and never gates a switch.
    catalog = {rad: defaultdict(list) for rad in (3, 4, 5)}
    for label, arm in old.items():
        for rad, groups in catalog.items():
            signature = tuple(
                sorted(
                    (h, w) for h, w in arm["source"].items() if int(h) in rooms[rad][0]
                )
            )
            groups[signature].append(label)
    result = {}
    for mode in MODES:
        settings = Counter()
        blocks = []
        regions = [Counter() for _ in range(3)]
        rows = data["trials"][mode]
        assert len(rows) == 64
        for j, row in enumerate(rows):
            start = 4 * j + int(mode == "offset")
            intended = [
                p["slot"] == int(mode == "partition") for p in prior[start : start + 4]
            ]
            books, _ = bilateral(row["report"], data["starts"], sites, geo["sink"])
            assert all(
                h in (12, closer) or not any(e[0] for e in book)
                for h, book in books.items()
            )
            close_credits, counts = [], []
            pulses = 0
            for issue, ticket, page, clock, op in books[witness]:
                assert not issue
                if ticket[0] == closer:
                    counts.append(pulses)
                    close_credits.append(clock)
                    pulses = 0
                else:
                    assert ticket[0] == 12
                    pulses += 1
            assert len(counts) == 4 and not pulses
            assert counts == [
                0 if mode == "held" and k == 2 else 1 + int(b)
                for k, b in enumerate(intended)
            ]
            # Every code symbol and closing delimiter was a whole paid turn.
            assert sum(e[0] for e in books[12]) == 3 * sum(counts)
            assert sum(e[0] for e in books[closer]) == 12
            _, grants = bilateral(row["source"], data["starts"], sites, geo["sink"])
            if 0 in counts:
                assert not grants and row["source"] == {}
                key = "blank"
            else:
                bits = [c == 2 for c in counts]
                donor = 3 if bits[0] else 0
                mask = sum(b << i for i, b in enumerate(bits[1:]))
                key = f"{mask}/{donor}"
                assert grants == {
                    h: 1
                    for h in [donor, *(h for b, h in zip(bits[1:], (9, 4, 6)) if b)]
                }
                assert row["source"] == old[key]["source"]
                for number, rad in enumerate((3, 4, 5)):
                    inside = rooms[rad][0]
                    signature = tuple(
                        sorted(
                            (h, w) for h, w in row["source"].items() if int(h) in inside
                        )
                    )
                    regions[number][signature] += 1
            settings[key] += 1
            blocks.append(
                dict(
                    firstSelectorCredit=start + 1,
                    closings=close_credits,
                    pulses=counts,
                    setting=key,
                )
            )
        result[mode] = dict(
            settings=settings,
            blocks=blocks,
            classReference={
                r: [
                    {"sourceSettings": sorted(keys), "count": reg[signature]}
                    for signature, keys in catalog[r].items()
                ]
                for r, reg in zip((3, 4, 5), regions)
            },
            occupiedInteriorCounts={
                r: sorted(reg.values(), reverse=True)
                for r, reg in zip((3, 4, 5), regions)
            },
        )
    # Post-acquisition checks on why the measured references differ.
    assert [p["slot"] for p in prior] == [j % 3 for j in range(257)]
    transfers = {}
    for mode in MODES[:-1]:
        row = result[mode]
        first_63 = Counter(b["setting"] for b in row["blocks"][:-1])
        assert len(first_63) == 3 and set(first_63.values()) == {21}
        ratios = {}
        for r, groups in row["classReference"].items():

            def weight(arm):
                (g,) = (g for g in groups if arm in g["sourceSettings"])
                return g["count"]

            assert len(row["occupiedInteriorCounts"][r]) == len(first_63)
            ratios[r] = str(Fraction(weight("2/0"), weight("1/0")))
        transfers[mode] = ratios
    assert all(len(set(values.values())) == 1 for values in transfers.values())
    assert [ratios[3] for ratios in transfers.values()] == ["1", "22/21", "21/22"]
    return dict(
        witness=witness,
        closer=closer,
        prior=prior,
        modes=result,
        transferReferenceRatios=transfers,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = run()
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    p = HERE / "readings.json.gz"
    if o.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Paid witness", result["witness"], "closing payer", result["closer"])
    for mode, row in result["modes"].items():
        print(mode, dict(row["settings"]), row["occupiedInteriorCounts"])
