"""Infer signed circulation and regional increments from separately challenged tasks."""

from collections import Counter
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import calibrate, read_meter, verify  # noqa: E402

A = (33360903, 33360896, 32674305, 32674310, 32674309, 33360898)
B = (32676889, 32676866, 32676871, 32676868, 32676893, 32676894)
BRIDGE = 32674307
ENDS = 33360900, 32676876
DONORS = (33363982, 33360908, 33358336), (32670746, 32676884, 32670726)
CUTS = (6, 9, 11, 12, 14)
FEEDERS = (
    ((33360896, 33363969), (33360898, 33360921)),
    ((32676866, 32670725), (32676894, 32676891)),
)


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def prices(rows):
    # Keep only the external grant count and the witnessed target.
    return {int(u): {r[4]: r[0] for r in records} for u, records in rows.items()}


def loop(price, ring):
    return sum(
        price[u][ring[(k + 1) % 6]] - price[u][ring[k - 1]] for k, u in enumerate(ring)
    )


def regional(price, chart, q, offsets, patch):
    value = 0
    for u in patch:
        tasks = price[u]
        earliest = min(tasks, key=tasks.get)
        side = chart[str(u)][0].index(earliest)
        units = 2 - tasks[earliest]
        value += units * q.get(u, 0) + offsets.get(u, (0, 0, 0))[side]
    return value


def infer(before, panels, chart, q, offsets, first, last, catch):
    # No earlier science book, donor, pilot switch or paid-path label here.
    patch = {*first[1:], BRIDGE, *last[2:5]}
    zero = prices(before)

    def inventory(p):
        return regional(p, chart, q, offsets, patch)

    assert min(zero[catch].values()) == 2
    observed = []
    for cut in CUTS:
        now = prices(panels[str(cut)])
        readings = []
        for ring in (first, last):
            total = loop(now, ring) - loop(zero, ring)
            assert total % 3 == 0
            readings.append(total // 3)
        observed.append((*readings, (inventory(now) - inventory(zero)) % 3))
    assert all(zero[catch][v] - now[catch][v] == 1 for v in zero[catch])
    return observed


def validate_assay(panel, chart, balances, credits, traffic, hand):
    for lane in (0, 1):
        stamps = credits.copy()
        for u in sorted(map(int, panel)):
            if u % 2 != lane:
                continue
            rows = panel[str(u)]
            assert len(rows) == 3 and set(row[1] for row in rows) == {0, 1, 2}
            for j, (cost, k, n, cu, v, r, cv) in enumerate(rows):
                assert v == chart[str(u)][0][k] and v % 2 != lane
                assert 3 <= r < 6 and chart[str(v)][1][r - 3] == u
                assert cost == j + 2 - balances[u] and cu == credits[u]
                assert n == 1 + traffic[u, v]
                stamps[v] += 1
                assert cv == stamps[v]
                assert k == (hand.setdefault(u, k) + j) % 3


def recover_payments(before, after, debit):
    """Two price panels and one total count per payer. No issue order."""
    result = Counter()
    for u, tasks in before.items():
        a = min(tasks)
        delta = {v: after[u][v] - tasks[v] for v in tasks}
        gaps = {v: (dv - delta[a]) // 3 for v, dv in delta.items()}
        assert all(delta[v] - delta[a] == 3 * gaps[v] for v in tasks)
        n = (debit[u] - sum(gaps.values())) // 3
        assert 3 * n + sum(gaps.values()) == debit[u]
        for v in tasks:
            assert n + gaps[v] >= 0
            result[u, v] = n + gaps[v]
    return result


def donor_test(case, d):
    # Post hoc field audit. Align by witnessed target even if its issue rank changed.
    def fields(panel):
        return {
            (int(u), row[4], j): value
            for u, rows in panel.items()
            for row in rows
            for j, value in enumerate(row)
        }

    probes = [(*edge, 6) for edge in FEEDERS[d]]
    # All lead differences precede a common outgoing ticket at the junction.
    legs = [case["trials"][str(u)]["legs"] for u in DONORS[d]]
    lead = {e[0] for record in legs for e in record[:5]}
    assert len(lead) == (12, 11)[d] and not lead.intersection(
        A + B + (BRIDGE, ENDS[1 - d])
    )
    for record in legs:
        assert len({e[0] for e in record[:5]}) == 5
        assert record[4][0] == ENDS[d] and record[4:] == legs[0][4:]
        assert all(e[2] not in lead for e in record[4:] if isinstance(e, list))
    baseline = fields(case["opening"])
    assert len(baseline) == 14 * 3 * 7
    for cut in CUTS:
        panels = [
            fields(case["trials"][str(u)]["samples"][str(cut)]) for u in DONORS[d]
        ]
        assert all(panel.keys() == baseline.keys() for panel in panels)
        assert {
            key for key in baseline if len({panel[key] for panel in panels}) > 1
        } == set(probes)
        assert [tuple(panel[k] - baseline[k] for k in probes) for panel in panels] == [
            (0, 0),
            (0, 1),
            (1, 0),
        ]


def audit(case, chart, q, offsets, d, broken=False):
    first, last = (A, B) if d == 0 else (B, A)
    catch = ENDS[1 - d]
    assert set(map(int, case["trials"])) == set(DONORS[d])
    assert set(map(int, case["opening"])) == set(A + B + (BRIDGE, catch))
    predictions = {
        int(s): infer(
            case["opening"], row["samples"], chart, q, offsets, first, last, catch
        )
        for s, row in case["trials"].items()
    }
    assert len(set(map(tuple, predictions.values()))) == 1
    donor_test(case, d)
    # Now open the independent funding, calibration and bilateral science records.
    prep = case["prep"]
    assert len(prep["grants"]) == 2
    balances = Counter(case["parked"])
    previous = {}
    payments, lost = verify(prep, chart, balances, previous)
    assert not lost and all(balances[u] == 1 for u in offsets)
    assert balances[catch] == 0
    assert balances[BRIDGE] == int(not broken)
    credits = Counter()
    traffic = Counter()
    for (u, v, tag), n in payments.items():
        assert not tag and n == 1 and u in (first[0], last[3])
        credits[v] += 1
        traffic[u, v] += 1
    for fork, choices in ((first[0], first[1::4]), (last[3], last[2:5:2])):
        target = next(
            v
            for v in choices
            if chart[str(fork)][0][(chart[str(fork)][0].index(v) + 1) % 3] in choices
        )
        assert set(prep["grants"]) & {fork, target} == (
            {fork} if traffic[fork, target] else {target}
        )
    hands = {u: (k + 1) % 3 for u, k in previous.items()}
    validate_assay(case["opening"], chart, balances, credits, traffic, hands)

    def meter(raw, stock, history):
        stage = dict(grants=sorted(offsets), books=raw)
        score = read_meter(stage, offsets)
        verify(stage, chart, stock.copy(), history.copy())
        return score

    base = meter(case["blank"], balances, previous)
    labels = []
    for donor in DONORS[d]:
        row = case["trials"][str(donor)]
        b, c, t, h = balances.copy(), credits.copy(), traffic.copy(), hands.copy()
        prior = previous.copy()
        assert b[donor] == 1
        b[donor] += 1
        active = donor
        path = [donor]
        assert len(row["legs"]) == 14
        flux = [0, 0]
        observed = []
        for step, event in enumerate(row["legs"], 1):
            if step == 10 and broken:
                assert active == BRIDGE and max(b.values()) == 1
                assert event == {"grant": last[3]} and b[last[3]] == 1
                b[last[3]] += 1
                active = last[3]
                path.append(active)
                continue
            u, k, v, r, n, cu, cv = event
            assert u == active and b[u] == 2
            assert b[v] == int(step != 14 and not (broken and step == 9))
            assert 0 <= k < 3 and 3 <= r < 6
            assert chart[str(u)][0][k] == v and chart[str(v)][1][r - 3] == u
            assert h.get(u, k) == k
            h[u] = (k + 1) % 3
            prior[u] = k
            t[u, v] += 1
            b[u] -= 1
            b[v] += 1
            c[v] += 1
            assert (n, cu, cv) == (t[u, v], c[u], c[v])
            path.append(v)
            active = v
            for idx, ring in enumerate((first, last)):
                if u in ring and v in ring:
                    delta = (ring.index(v) - ring.index(u)) % 6
                    assert delta in (1, 5)
                    flux[idx] += 1 if delta == 1 else -1
            if step in CUTS:
                samples = row["samples"][str(step)]
                assert samples.keys() == case["opening"].keys()
                validate_assay(samples, chart, b, c, t, h)
                observed.append(tuple(flux))
        assert path[5] == first[0] and path[9] == BRIDGE and path[14] == catch
        assert all(b[u] == 1 for u in offsets)
        launch = (meter(row["meter"], b, prior) - base) % 3
        assert launch == q.get(donor, 0)
        x, y = [{1: 1, 2: -1}[q[path[k]]] for k in (6, 12)]
        assert all(not q.get(path[k], 0) for k in (5, 7, 8, 9, 10, 11, 13, 14))
        expected = [
            (x, 0, x % 3),
            (3 * x, 0, x % 3),
            (3 * x, -y, x % 3),
            (3 * x, -2 * y, (x - y) % 3),
            (3 * x, -3 * y, (x - y) % 3),
        ]
        assert observed == [pair[:2] for pair in expected]
        assert predictions[donor] == expected
        # Where is the signed contribution? Only the listed task prices
        # enter this spatial comparison, and the launch determines no sign.
        patch = {*first[1:], BRIDGE, *last[2:5]}
        opening = prices(case["opening"])
        for cut in CUTS:
            now = prices(row["samples"][str(cut)])
            tickets = Counter(
                (e[0], e[2])
                for e in row["legs"][:cut]
                if isinstance(e, list) and e[0] in opening
            )
            debit = Counter(u for u, _ in tickets.elements())
            assert recover_payments(opening, now, debit) == tickets
            changes = {}
            for u in patch:
                delta = (
                    regional(now, chart, q, offsets, {u})
                    - regional(opening, chart, q, offsets, {u})
                ) % 3
                if delta:
                    changes[u] = delta
            expected_sites = {path[6]: x % 3}
            if cut >= 12:
                expected_sites[path[11]] = (-y) % 3
            assert changes == expected_sites
            # The extra spending power moves beyond the first signed site.
            saving = {
                u for u in patch if min(now[u].values()) < min(opening[u].values())
            }
            expected_saving = {path[cut]} if cut < 12 else set()
            if broken and cut >= 9:
                expected_saving.add(BRIDGE)
            assert saving == expected_saving
            free = {u for u in patch if min(now[u].values()) == 0}
            assert free == (
                {path[cut]} if cut < 12 and not (broken and cut == 9) else set()
            )
            assert min(now[path[6]].values()) == int(cut != 6)
        labels.append((launch, x, y))
    return labels


def compare(whole, split):
    assert set(whole["parked"]) - {BRIDGE} == set(split["parked"])
    assert whole["prep"] == split["prep"]
    for donor, trial in whole["trials"].items():
        second = split["trials"][donor]
        assert trial["legs"][:9] == second["legs"][:9]
        assert trial["legs"][9][0] == BRIDGE
        assert trial["legs"][9][2] == second["legs"][9]["grant"]
        assert trial["legs"][10][5] == 1 and second["legs"][10][5] == 0
        for cut in (0, *CUTS):
            a = prices(trial["samples"][str(cut)] if cut else whole["opening"])
            b = prices(second["samples"][str(cut)] if cut else split["opening"])
            assert all(a[u] == b[u] for u in a if u != BRIDGE)
            if cut == 9:
                assert all(b[BRIDGE][v] - a[BRIDGE][v] == 1 for v in a[BRIDGE])


def compare_preset(whole, preset, d, x, y, offsets, chart):
    first, last = (A, B) if d == 0 else (B, A)
    assert whole["parked"] == preset["parked"]
    assert preset["prep"]["books"] == {}
    assert prices(whole["opening"]) == prices(preset["opening"])
    for index, (fork, setting, arrival) in enumerate(
        ((first[0], x, 4), (last[3], y, 9))
    ):
        fill = preset["prep"]["grants"][index]
        assert whole["prep"]["grants"][index] == (fork if setting else fill)
        prior = bytes.fromhex(whole["prep"]["books"].get(str(fork), ""))
        assert len(prior) == setting and all(w < 3 for w in prior)
        for case, expected in ((whole, setting), (preset, 0)):
            assert {row[3] for row in case["opening"][str(fill)]} == {expected}
            for row in case["trials"].values():
                legs = row["legs"]
                assert all(fork not in (event[0], event[2]) for event in legs[:arrival])
                assert legs[arrival][2] == fork and legs[arrival][6] == 1
    for donor, trial in whole["trials"].items():
        matched = preset["trials"][donor]
        assert trial["legs"] == matched["legs"]
        assert trial["meter"] == matched["meter"]
        for cut in CUTS:
            assert prices(trial["samples"][str(cut)]) == prices(
                matched["samples"][str(cut)]
            )

    def blank(case):
        return read_meter(dict(grants=sorted(offsets), books=case["blank"]), offsets)

    assert blank(whole) == blank(preset)
    assert (whole["blank"] != preset["blank"]) == (x == 0 and y == 1)
    assert whole["blank"].keys() == preset["blank"].keys()
    assert "32676880" in whole["blank"] and "32676880" not in whole["prep"]["books"]
    for station in whole["blank"]:
        a, b = [bytes.fromhex(case["blank"][station]) for case in (whole, preset)]
        assert Counter(a) == Counter(b)
        assert [w for w in a if w < 3] == [w for w in b if w < 3]
        if x == 0 and y == 1 and station == "32676880":
            assert 3 <= a[0] < 6 and b[0] == 0
            assert chart[station][1][a[0] - 3] == 32676977
            assert chart[station][0][b[0]] == 32674313


def main():
    calibration = unpack(HERE.parent / "books.json.gz")
    q, offsets = calibrate(calibration)
    archive = unpack(HERE / "books.json.gz")
    split = unpack(HERE / "split.json.gz")
    preset = unpack(HERE / "preset.json.gz")
    assert len(archive["cases"]) == len(split["cases"]) == len(preset["cases"]) == 16
    assert archive["rosters"] == split["rosters"] == preset["rosters"]
    for priority, d in product(range(2), repeat=2):
        chart = archive["rosters"][priority]
        for u in offsets:
            assert chart[str(u)][0] == calibration["rosters"][0][str(u)][0]
        labels = []
        for x, y in product(range(2), repeat=2):
            key = f"{priority}/{d}/{x}/{y}"
            case = archive["cases"][key]
            result = audit(case, chart, q, offsets, d)
            other = split["cases"][key]
            assert (
                audit(other, split["rosters"][priority], q, offsets, d, True) == result
            )
            compare(case, other)
            sim = preset["cases"][key]
            assert audit(sim, chart, q, offsets, d) == result
            compare_preset(case, sim, d, x, y, offsets, chart)
            labels.extend(result)
            print(key, result)
        assert Counter(labels) == Counter(product(range(3), (-1, 1), (-1, 1)))
    print(
        "48 free flights, 48 interruptions, 48 preset controls. Signed cuts, prices, both circulations and two donor receipts verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
