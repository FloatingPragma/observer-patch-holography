"""Independently read the signed preparations, task prices and caught flights."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
prior = runpy.run_path(str(BASE / "check.py"))
read_books, signed = prior["read_books"], prior["signed"]


def payment(attempt, roster, u):
    local, paid = read_books(attempt["books"], roster)
    if attempt["status"] == 8:
        assert not local and not paid
        return None
    assert attempt["status"] == 0
    (((src, dst, mark), n),) = paid.items()
    assert src == u and n == 1 and mark == 0
    assert local[u] == [("out", dst, 0)]
    if dst // 2 % 257 != 139:
        assert local[dst] == [("in", u, 0)]
    return dst


def task(attempts, roster, home):
    prices, targets = [], []
    fuel = 0
    for entry in attempts:
        dest = payment(entry, roster, home)
        if dest is None:
            fuel += 1
        else:
            prices.append(fuel)
            targets.append(dest)
    assert len(targets) == 3 and set(targets) == set(roster[str(home)][0])
    return prices, targets


def assay(data, roster, q, offsets):
    first = prior["assay"](data["reporters"], roster, offsets)
    stocks = {}
    assert set(map(int, data["weightedStocks"])) == set(q)
    for name, entries in data["weightedStocks"].items():
        home = int(name)
        destinations = [payment(record, roster, home) for record in entries]
        assert destinations[-1] is None and all(
            x is not None for x in destinations[:-1]
        )
        stock = len(destinations) - 2
        assert stock >= 0
        stocks[home] = stock
    return first, stocks


def value(a, q):
    outlook, stock = a
    return sum(outlook.values()) + sum(q[u] * n for u, n in stock.items())


def loaded_ranges():
    first = runpy.run_path(str(HERE.parent / "read_marks.py"))["first"]
    archive = json.loads(gzip.decompress((HERE / "echo-books.json.gz").read_bytes()))
    intervals, doors, enrolled = {}, {}, set()
    controls = Counter()
    for width, trials in archive.items():
        for trial in trials:
            g, p, extra, dose, mark = [
                trial[k] for k in ("guide", "priority", "extra", "dose", "mark")
            ]
            key = (width, g, p, extra, dose, mark)
            assert key not in enrolled
            enrolled.add(key)
            caller, source = trial["probe"], trial["source"]
            for name, words in (("probe", caller), ("source", source)):
                # The mate has the same inputs and payments with only the reply bit removed.
                directions = bytes(b % 8 for b in bytes.fromhex(words))
                assert doors.setdefault((*key[:-1], name), directions) == directions
            returned = first(caller, True, 3)
            if not dose:
                assert not returned
                controls["loadedWithoutPulse"] += 1
            elif not mark:
                assert not returned
                controls["fundedWithoutMark"] += 1
            else:
                start = first(caller, False, 1)
                question = first(source, True, 1)
                answer = first(source, False, 3)
                assert (
                    start["credit"] == 0
                    and question["version"] == 1
                    and answer["version"] == 2
                )
                assert question["credit"] == answer["credit"] == 1 and returned
                assert not first(source, False, 2) and not first(caller, True, 2)
                assert (
                    intervals.setdefault((g, p, extra), returned["credit"])
                    == returned["credit"]
                )
                controls["recognizedReturns"] += 1
    assert (
        len(enrolled) == 192 and set(controls.values()) == {64} and len(intervals) == 16
    )
    rows = [
        dict(guide=g, priority=p, extra=x, receipt=n)
        for (g, p, x), n in sorted(intervals.items())
    ]
    return dict(trials=len(enrolled), **controls, readings=rows)


def check():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((BASE / "books.json.gz").read_bytes()))
    ranges = json.loads((HERE.parent / "marked-readings.json").read_text())
    P, S, J = d["probe"], d["source"], d["meter"]
    sites = d["neighbours"]
    witnesses = [33360900, 32676979]
    results = {}
    bypasses = {}
    trials = 0
    for panel, ref in zip(d["panels"], old["panels"], strict=True):
        g, p = panel["guide"], panel["priority"]
        assert (g, p) == (ref["guide"], ref["priority"])
        assert set(ref["roster"]).isdisjoint(panel["witnessRoster"])
        roster = ref["roster"] | panel["witnessRoster"]
        assert sites == roster[str(P)][0]
        q, offsets = prior["meter"](roster, old["support"], old["reporters"])
        assert len(q) == 36 and len(offsets) == 85
        readings = {
            name: assay(data, roster, q, offsets)
            for name, data in panel["assays"].items()
        }
        base = value(readings["blank"], q)
        signs = {key: signed(value(data, q) - base) for key, data in readings.items()}
        assert signs == {
            "blank": 0,
            "source": 1,
            str(P): -1,
            **{str(u): 1 for u in sites},
        }
        for name, (outlook, stocks) in readings.items():
            blank, initial = readings["blank"]
            assert blank == outlook
            admissions = (
                [] if name == "blank" else [S] if name == "source" else [P, int(name)]
            )
            assert {
                u: n - initial[u] for u, n in stocks.items() if n != initial[u]
            } == dict(Counter(x for x in admissions if x in q))
        assert len(panel["runs"]) == 8
        for first in (True, False):
            arms = {v["extra"]: v for v in panel["runs"] if v["sourceFirst"] == first}
            reference = next(
                z
                for z in ref["runs"]
                if (z["source"], z["probe"], z["sourceFirst"]) == (0, 0, first)
            )
            home_extra = arms[P]
            mirror = payment(home_extra["trajectory"][0], roster, P)
            assert mirror in sites
            bypass = arms[mirror]
            assert home_extra["trajectory"][1:] == bypass["trajectory"]
            assert home_extra["catcherAfter"] == bypass["catcherAfter"]
            final = {
                u: assay(a["finalAssay"], roster, q, offsets) for u, a in arms.items()
            }
            on, stocks = final[P]
            direct, other_stocks = final[mirror]
            assert stocks == other_stocks
            different = [u for u in on if on[u] != direct[u]]
            assert different == [P] and signed(on[P] - direct[P]) == 1
            # Check local first-paid destinations as well as their signed readout.
            all_payees = []
            for arm in (home_extra, bypass):
                local, _ = read_books(arm["finalAssay"]["reporters"], roster)
                all_payees.append(
                    {u: next(v for k, v, _ in local[u] if k == "out") for u in on}
                )
            assert [u for u in on if all_payees[0][u] != all_payees[1][u]] == [P]
            first_payees = [payments[P] for payments in all_payees]
            localized = dict(
                guide=g,
                directExtraAt=mirror,
                probeNextPayees=first_payees,
                changedSignedReporters=different,
                equalWeightedStocks=len(stocks),
                equalReporters=len(on) - 1,
            )
            assert bypasses.setdefault(g, localized) == localized
            jbook = None
            for extra, a in arms.items():
                assert a["legs"] == reference["legs"]
                assert (
                    sum(sum(read_books(leg, roster)[1].values()) for leg in a["legs"])
                    == 10
                )
                assert signed(value(final[extra], q) - base) == signed(
                    signs[str(extra)] + signs["source"]
                )
                sequence = [extra]
                for i, step in enumerate(a["trajectory"], 1):
                    dest = payment(step, roster, sequence[-1])
                    if dest is None:
                        assert i == len(a["trajectory"])
                    else:
                        sequence.append(dest)
                assert sequence[-1] == a["end"] in witnesses and J not in sequence
                assert a["trajectory"][-1]["status"] == 8
                before, targets = task(a["atCut"], roster, J)
                after, targets_after = task(a["afterFlight"], roster, J)
                assert targets == targets_after and targets[0] == old["payee"]
                assert a["atCut"] == a["afterFlight"] and before == after
                assert before == ([1, 2, 3] if g == 0 else [0, 1, 2])
                witness_readings = []
                for site in witnesses:
                    b, t = task(a["catcherBefore"][str(site)], roster, site)
                    f, t2 = task(a["catcherAfter"][str(site)], roster, site)
                    assert t == t2 and b in ([1, 2, 3], [2, 3, 4])
                    assert f == [x - int(site == a["end"]) for x in b]
                    witness_readings.append(f[0])
                local, _ = read_books(a["freeFromCut"], roster)
                free_history = local.get(J, [])
                cleared, _ = task(a["afterClearance"], roster, J)
                assert cleared == [1, 2, 3]
                signature = (
                    a["atCut"],
                    a["afterFlight"],
                    free_history,
                    a["afterClearance"],
                )
                if jbook is None:
                    jbook = signature
                assert jbook == signature
                row = dict(
                    guide=g,
                    extra=extra,
                    probeSign=signs[str(extra)],
                    secondPath=sequence,
                    meterCumulativePrices=before,
                    catcherFirstPrices=witness_readings,
                    finalJointSign=signed(value(final[extra], q) - base),
                    freeMeterIssues=sum(k == "out" for k, _, _ in free_history),
                    freeMeterReceipts=sum(k == "in" for k, _, _ in free_history),
                    postClearanceCumulativePrices=cleared,
                )
                key = (g, extra)
                assert results.setdefault(key, row) == row
                trials += 1
    assert trials == 32
    return dict(
        probe=P,
        source=S,
        meter=J,
        enrolled=trials,
        sourceSign=1,
        captureSites=witnesses,
        loadedRanges=loaded_ranges(),
        rangeReadings=[
            dict(
                guide=x["guide"],
                priority=x["priority"],
                receipt=x["callerFirstJointReceipt"]["credit"],
            )
            for x in ranges["settings"]
            if x["caller"] == P
        ],
        bypassControls=[bypasses[g] for g in (0, 1)],
        comparisons=list(results.values()),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    measured = check()
    raw = json.dumps(measured, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        f"{measured['enrolled']} preparations; matched flights differ at one of 85 signed reporters."
    )
