"""Score an independently signed second inlet and a full-minus-vacant target."""

from collections import Counter
from itertools import permutations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "check.py"))
load, panel, calibrate, sparse, contacts, working = (
    parent[k] for k in ("load", "panel", "calibrate", "sparse", "contacts", "working")
)


def instrument(rows, reference, stock, credits, debits, traffic, q, offsets, ledger):
    readings = panel(rows, reference["roster"], traffic, credits)
    assert set(readings) == set(reference["cold"])
    signed = {}
    for v, (count, side) in readings.items():
        assert count == stock[v]
        n, h = reference["cold"][v]
        assert side == (h + debits[v]) % 3
        table = offsets.get(v, (0, 0, 0))
        signed[v] = (count - n) * q.get(v, 0) + table[side] - table[h]
    assert sparse(signed) == sparse(ledger)
    return readings


def inspect(row, sites, roster, occupied, source, probe, q, offsets):
    h, c, a, b, m, n, e, p, opposite, zero = sites
    residents = {h, a, b, e, opposite, zero} | ({c} if occupied else set())
    first = {
        h: c,
        a: h,
        b: h,
        c: h,
        opposite: e,
        zero: e,
        e: c,
        m: contacts(m)[0],
        n: contacts(n)[0],
        p: contacts(p)[0],
    }
    grants = [v for v in (source, probe) if v is not None]
    assert row["grants"] == grants
    stock = Counter(residents)
    traffic, credits, debits = Counter(), Counter(), Counter()
    cold = panel(row["cold"], roster, traffic, credits)
    assert set(cold) == set(sites)
    for v, (count, side) in cold.items():
        assert count == int(v in residents) and contacts(v)[side] == first[v]
    ref = dict(cold=cold, roster=roster)
    stock.update(grants)
    signed = Counter({v: q.get(v, 0) for v in grants})
    current = instrument(
        row["admission"], ref, stock, credits, debits, traffic, q, offsets, signed
    )
    ingress = []
    two = None
    payer_at_c = []
    for cut in row["cuts"]:
        sent, got = Counter(), Counter()
        for name, raw in cut["entries"].items():
            v = int(name)
            doors, payers = roster[name]
            for word in bytes.fromhex(raw):
                assert word < 6
                if word < 3:
                    assert word == (cold[v][1] + debits[v]) % 3
                    sent[v, doors[word]] += 1
                    debits[v] += 1
                else:
                    sender = payers[word - 3]
                    got[sender, v] += 1
                    credits[v] += 1
                    if v == c:
                        payer_at_c.append(sender)
        assert sent and sent == got
        (lane,) = {v % 2 for v, w in sent}
        assert Counter(v for v, w in sent.elements()) == {
            v: min(3, amount - 1)
            for v, amount in stock.items()
            if v % 2 == lane and amount > 1
        }
        for (v, w), num in sent.items():
            stock[v] -= num
            stock[w] += num
            signed[v] -= num * q.get(w, 0)
            signed[w] += num * q.get(w, 0)
        traffic.update(sent)
        assert min(stock.values()) >= 0 and sum(stock.values()) == len(residents) + len(
            grants
        )
        current = instrument(
            cut["panel"], ref, stock, credits, debits, traffic, q, offsets, signed
        )
        ingress.append(cut["entries"])
        if set(sent) == {(h, c), (e, c)}:
            assert two is None and credits[c] == 2 and not debits[c]
            assert payer_at_c == [v for v in roster[str(c)][1] if v in (h, e)]
            assert set(sent.values()) == {1}
            r = cut["panel"][str(c)]
            assert (r[0][4], r[1][4]) == (h, p) and (r[0][0], r[1][0]) == (
                0,
                1 - occupied,
            )
            assert (current[c][0], signed[c] % 3) == (2 + occupied, 2 * q[c] % 3)
            two = cut["panel"][str(c)]
    assert all(v <= 1 for v in stock.values())
    assert sum(signed.values()) % 3 == sum(q.get(v, 0) for v in grants) % 3
    deposits = Counter({v: stock[v] - int(v in residents) for v in sites})
    assert all(num >= 0 for num in deposits.values())
    expected = set()
    if source is not None and probe is not None:
        assert two is not None
        expected = {m if source == a else n, p if occupied else c}
        assert credits[c] == 2 and debits[c] == 1 + occupied
        assert traffic[c, h] == 1 and traffic[c, p] == occupied
        named = next(row for row in cut["panel"][str(c)] if row[4] == h)
        assert named[0] == 3 - occupied
        for catcher in (m, n, p):
            first_task = cut["panel"][str(catcher)][0]
            assert first_task[4] == contacts(catcher)[0] and first_task[0] == 2 - int(
                catcher in expected
            )
    elif source is not None:
        expected = {c if not occupied else (m if source == a else n)}
    elif probe is not None:
        expected = {p if occupied else c}
    assert +deposits == Counter(expected)
    return dict(
        traffic=traffic,
        sources=grants,
        signed=sparse(signed),
        cold=cold,
        end=current,
        books=ingress,
        two=two,
        deposits=expected,
    )


def compare_target(full, vacant, sites, q, offsets):
    h, c, a, b, m, n, e, p, opp, zero = sites
    for epoch, location in (("cold", c), ("end", p)):
        work, charge = {}, {}
        for v in sites:
            nf, hf = full[epoch][v]
            nv, hv = vacant[epoch][v]
            table = offsets.get(v, (0, 0, 0))
            work[v] = nf - nv
            charge[v] = q.get(v, 0) * work[v] + table[hf] - table[hv]
        assert {v: k for v, k in work.items() if k} == {location: 1}
        assert sparse(charge) == {c: q[c]}
    assert full["traffic"] == vacant["traffic"] + Counter({(c, p): 1})
    assert q.get(p, 0) == 0
    assert full["end"][c][0] == vacant["end"][c][0] == 1
    assert full["end"][c][1] == (vacant["end"][c][1] + 1) % 3


def compare_probe(opp_run, zero_run, sites):
    h, c, a, b, m, n, e, p, opp, zero = sites
    assert opp_run["two"] == zero_run["two"]
    other = {str(v) for v in (e, opp, zero)}

    def select(rows):
        return [
            {u: words for u, words in cut.items() if u not in other} for cut in rows
        ]

    assert select(opp_run["books"]) == select(zero_run["books"])
    assert opp_run["deposits"] == zero_run["deposits"]


def main():
    data = load(HERE / "books.json.gz")
    q, offsets = calibrate(load(parent["PARTICLES"] / "charge" / "books.json.gz"))
    assert [g[:2] for g in data["groups"]] == [
        [32676887, 32676882],
        [32670721, 32676864],
    ]
    assert len(data["cases"]) == 72
    for i, sites in enumerate(data["groups"]):
        h, c, a, b, m, n, e, p, opp, zero = sites
        assert len(set(sites)) == 10 and q[a] == q[b] == q[c] == 1 + i
        assert q[opp] == 3 - q[c] and not set((h, e, p, zero, m, n)).intersection(q)
        side = contacts(c).index(h)
        assert contacts(c)[(side + 1) % 3] == p and contacts(c)[(side + 2) % 3] == e
        assert set(contacts(e)) == {c, opp, zero} and set(contacts(h)) == {c, a, b}
        for pri, roster in enumerate(data["rosters"]):
            for name, (doors, payers) in roster.items():
                assert tuple(doors) == contacts(int(name))
                assert payers == sorted(
                    (v for v in doors if working(v)), reverse=bool(pri)
                )
            observed = {}
            for source_name, src in (("blank", None), ("A", a), ("B", b)):
                for probe_name, probe in (
                    ("off", None),
                    ("opposite", opp),
                    ("zero", zero),
                ):
                    for resident in (0, 1):
                        row = data["cases"][
                            f"{i}/{pri}/{resident}/{source_name}/{probe_name}"
                        ]
                        observed[resident, src, probe] = inspect(
                            row, sites, roster, resident, src, probe, q, offsets
                        )
                    if src is not None and probe is not None:
                        compare_target(
                            observed[1, src, probe],
                            observed[0, src, probe],
                            sites,
                            q,
                            offsets,
                        )
                if src is not None:
                    for resident in (0, 1):
                        compare_probe(
                            observed[resident, src, opp],
                            observed[resident, src, zero],
                            sites,
                        )
                        for probe in (opp, zero):
                            row = observed[resident, src, probe]
                            # Both intakes precede either output. Test two full
                            # assignments against the gross scientific edges.
                            starts = {src: [src, h, c], probe: [probe, e, c]}
                            tails = (
                                [h, a, m] if src == a else [h, a, h, b, n],
                                [p] if resident else [],
                            )
                            endings = set()
                            for order in permutations((src, probe)):
                                counts = Counter()
                                reaches = {}
                                for origin, tail in zip(order, tails):
                                    path = starts[origin] + tail
                                    counts.update(zip(path, path[1:]))
                                    reaches[origin] = path[-1]
                                assert (
                                    counts == row["traffic"]
                                    and set(reaches.values()) == row["deposits"]
                                )
                                endings.add(reaches[src])
                            assert endings == row["deposits"]
                            paired = Counter(row["deposits"])
                            solo = Counter(observed[resident, src, None]["deposits"])
                            solo.update(observed[resident, None, probe]["deposits"])
                            solo.subtract(paired)
                            difference = {v: val for v, val in solo.items() if val}
                            assert difference == (
                                {} if resident else {c: 1, (m if src == a else n): -1}
                            )
    print(
        "72 exposures. Independent signed inputs and both final deposits are accounted for."
    )
    print(
        "An occupied target adds one C-to-P payment; its signed difference stays at C."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
