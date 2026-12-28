"""Pair the two sides of each survey ticket and independently test the radial forecast."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from disjoint_cuts import CUT, book, incidence, load  # noqa: E402
from cut_variance.shared.measure import rims  # noqa: E402
from cut_variance.source_telemetry.held_work.verify import after_source  # noqa: E402


def covariance(x, y):
    n = len(x)
    return Q(n * sum(a * b for a, b in zip(x, y, strict=True)) - sum(x) * sum(y), n * n)


def streams(sites, raw, ledgers):
    early, late = {}, {}
    for h, (start, middle, end) in ledgers.items():
        assert start == sites[h]["credit"] + sites[h]["debit"]
        w = raw.get(h, b"")
        assert start <= middle <= end and end == start + len(w)
        if start < middle:
            early[h] = w[: middle - start]
        if middle < end:
            late[h] = w[middle - start :]
    assert set(raw) <= ledgers.keys()
    return early, late


def payments(sites, raw):
    events, _, _, send, hit, _, _ = incidence(sites, raw)
    counts, sample = Counter(), []
    for ticket, i in send.items():
        u, side, _ = ticket
        v = sites[u]["near"][side]
        counts[u, v] += 1
        if ticket in hit:
            j = hit[ticket]
            assert events[i][5] == events[j][5] and events[j][0] == v
            sample.append([list(ticket), list(events[i][:3]), list(events[j][:3])])
        else:
            assert v not in sites
    return counts, sample


def side_flux(paid, cut):
    return sum(paid[u, v] - paid[v, u] for u, v in cut)


def inventory(paid, gates):
    return Counter({h: sum(n for (_, v), n in paid.items() if v == h) for h in gates})


def worked(sites, tape, got):
    flow, receipt = payments(sites, book(tape))
    senders = Counter()
    for (u, v), n in flow.items():
        senders[u] += n
    assert senders == got
    return flow, receipt


def check():
    archive = load(HERE / "books.json.gz")
    response = {}
    annular = {}
    dose_curves = {}
    distinct = set()
    blind_total = []
    witness = {}
    max_work_misses = 0
    for seed in (1501, 1502):
        doc = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else HERE.parents[1] / "parity_report/recovery/held/books.json.gz"
        )
        cold = {int(h): s for h, s in doc["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(rims(cold, sink))[:9]
        stations = {v for _, rim in cuts for edge in rim for v in edge}
        donors = (0, 2, 4, 6)
        halo = sorted(cuts[8][0] - cuts[7][0])[:4]
        rows = {}
        for m in range(16):
            prefix = book(doc["modes"]["location"]["runs"][str(m)]["words"])
            sites = after_source(cold, prefix)
            bits = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in donors]
            assert bits == [1 - (m >> i & 1) for i in range(4)]
            modes = ("8",) if seed == 1501 else ("8", "7", "balanced", "opposed")
            if seed == 1502:
                modes += tuple(f"dose{s}" for s in range(15) if m & ~s == 0)
            completed = {}
            for mode in modes:
                radius = 7 if mode == "7" else 8
                gates = {v for _, v in cuts[radius][1]}
                key = f"{seed}/{m}/{mode}"
                distinct.add(key)
                trial = archive[key]
                slots = {int(h): t for h, t in trial["windows"].items()}
                assert slots.keys() == stations
                early, late = streams(sites, book(trial["pulses"]), slots)
                early_paid, _ = payments(sites, early)
                half = after_source(sites, early)
                late_paid, _ = payments(half, late)
                paid = early_paid + late_paid
                assert all(u not in gates for u, v in paid)
                first = inventory(early_paid, gates)
                all_work = inventory(paid, gates)
                _, witnessed = worked(half, trial["earlyTasks"], first)
                end = after_source(half, late)
                tasks, _ = worked(end, trial["tasks"], all_work)
                completed[mode] = paid, tasks
                enabled = int(mode[4:]) if mode.startswith("dose") else 15
                source = Counter(
                    {h: 1 for i, h in enumerate(donors) if enabled >> i & 1}
                )
                timed = Counter(
                    {h: b for h, b in zip(donors, bits, strict=True) if h in source}
                )
                if mode in ("balanced", "opposed"):
                    source.update(dict.fromkeys(halo, 2))
                    timed.update(
                        {
                            h: 1 if mode == "balanced" else 2 * (1 - b)
                            for h, b in zip(halo, bits, strict=True)
                        }
                    )
                assert (
                    first.total() == timed.total()
                    and all_work.total() == source.total()
                )
                for stream, amounts in ((paid, source), (early_paid, timed)):
                    balance = Counter()
                    for (u, v), n in stream.items():
                        balance[u] += n
                        balance[v] -= n
                    assert all(balance[h] == amounts[h] for h in cuts[radius][0])
                z = []
                for i, (inside, rim) in enumerate(cuts):
                    x, n = sum(timed[h] for h in inside), sum(source[h] for h in inside)
                    if i > radius:
                        x = n = 0  # all actual launches ended inside this passive cut
                    outward = side_flux(early_paid, rim)
                    later = side_flux(late_paid, rim)
                    assert (outward, later) == (x, n - x)
                    z.append(Q(outward - later, 2))
                rows[m, mode] = z
                if seed == 1502 and m in (0, 1, 5, 15) and not mode.startswith("dose"):
                    witness[f"{m}/{mode}"] = dict(
                        earlyCount=first.total(),
                        earlyPaidReceipt=witnessed[:1],
                        earlyTaskAt45=[row for row in witnessed if row[0][0] == 45],
                        allTasks=all_work.total(),
                        signedCutSeven=str(z[7]),
                        signedCutEight=str(z[8]),
                        spreadEarlyCatch={
                            str(h): n for h, n in sorted(first.items()) if n
                        },
                    )
                max_work_misses = max(max_work_misses, first.total() - len(witnessed))
            if seed == 1502:
                distinct.add(f"{seed}/{m}/blank")
                trial = archive[f"{seed}/{m}/blank"]
                blank_flow, _ = payments(sites, book(trial["pulses"]))
                stop = after_source(sites, book(trial["pulses"]))
                blank_tasks, _ = payments(stop, book(trial["tasks"]))
                assert (blank_flow, blank_tasks) == completed["8"]
                assert completed["balanced"] == completed["opposed"]
                blind_total.append(sum(blank_tasks.values()))

        dy = []
        for s in range(16):
            keep = [m for m in range(16) if m & ~s == 0]
            for radius in range(9):
                for other in range(radius + 1):
                    xs, ys = ([rows[m, "8"][k] for m in keep] for k in (radius, other))
                    expected = sum(
                        1
                        for i, h in enumerate(donors)
                        if s >> i & 1 and h in cuts[radius][0] and h in cuts[other][0]
                    )
                    assert covariance(xs, ys) == Q(expected, 4)
                cumulative = [sum(rows[m, "8"][: radius + 1]) for m in keep]
                variance = covariance(cumulative, cumulative)
                expected = sum(
                    sum(h in region for region, _ in cuts[: radius + 1]) ** 2
                    for i, h in enumerate(donors)
                    if s >> i & 1
                )
                assert variance == Q(expected, 4)
                if s == 15:
                    dy.append(str(variance))
            if seed == 1502:
                key = "8" if s == 15 else f"dose{s}"
                series = []
                for k in (1, 2, 3):
                    values = [sum(rows[m, key][6 : 6 + k]) for m in keep]
                    assert sum(values) == 0
                    power = covariance(values, values)
                    assert power == Q(s.bit_count() * k * k, 4)
                    series.append(str(power))
                dose_curves[str(s)] = series
            for n in (1, 2, 3):
                xs = [sum(rows[m, "8"][6 : 6 + n]) for m in keep]
                assert covariance(xs, xs) == Q(n * n * s.bit_count(), 4)
        response[str(seed)] = dy
        if seed == 1502:
            for mode in ("8", "7", "balanced", "opposed"):
                x, y = ([rows[m, mode][k] for m in range(16)] for k in (7, 8))
                vals = [
                    covariance(x, x),
                    covariance(y, y),
                    covariance(x, y),
                    covariance(
                        [u + v for u, v in zip(x, y)], [u + v for u, v in zip(x, y)]
                    ),
                ]
                annular[mode] = list(map(str, vals))
            assert annular == {
                "8": ["1", "1", "1", "4"],
                "7": ["1", "0", "0", "1"],
                "balanced": ["1", "1", "1", "4"],
                "opposed": ["1", "1", "-1", "0"],
            }
            for k in (7, 8):
                assert Counter(rows[m, "balanced"][k] for m in range(16)) == Counter(
                    rows[m, "opposed"][k] for m in range(16)
                )
    assert distinct == archive.keys() and len(archive) == 161
    assert max_work_misses == 0
    assert blind_total == [4] * 16
    assert response["1501"] == response["1502"]
    return dict(
        emitters=donors,
        actualFundedMasks=dose_curves,
        annularEmitters=halo,
        cumulativeVarianceByDepth=response,
        cutSevenEight=["varianceSeven", "varianceEight", "covariance", "varianceSum"],
        heldModes=annular,
        blindEarlyLoad=4,
        largestOneSidedEarlyTaskCount=max_work_misses,
        witnesses=witness,
    )


def fresh_route(sites, words, region):
    events, tickets, _, issued, received, _, _ = incidence(sites, words)
    assert issued.keys() == received.keys()
    after_source(sites, words)  # Verify the native next door on every issue.
    local = {
        h: iter(sorted((e for e in events if e[0] == h), key=lambda e: e[1]))
        for h in words
    }
    home = 0
    route = []
    while home in region:
        sender = next(local[home])
        ticket = sender[4]
        assert sender == events[issued[ticket]]
        arrival = events[received[ticket]]
        home = arrival[0]
        assert next(local[home]) == arrival
        route.append((ticket, sender[:3], arrival[:3], sender[5]))
    assert len(route) == len(tickets) and all(
        next(entries, None) is None for entries in local.values()
    )
    return route


def check_after_load():
    full = load(HERE / "books.json.gz")
    probes = load(HERE / "after-load.json.gz")
    src = load(HERE.parents[1] / "parity_report/recovery/held/books.json.gz")
    cold = {int(h): row for h, row in src["sites"].items()}
    (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
    region = list(rims(cold, sink))[8][0]
    results = {}
    for m in range(16):
        start = after_source(
            cold, book(src["modes"]["location"]["runs"][str(m)]["words"])
        )
        routes = []
        for mode in ("balanced", "opposed"):
            old = full[f"1502/{m}/{mode}"]
            at = after_source(start, book(old["pulses"]))
            ready = after_source(at, book(old["tasks"]))
            routes.append(fresh_route(ready, book(probes[str(m)][mode]), region))
        assert (
            probes[str(m)]["balanced"] == probes[str(m)]["opposed"]
            and routes[0] == routes[1]
        )
        diff = {
            f: count
            for f, count in probes[str(m)]["unequalEntriesBeforePulse"].items()
            if count
        }
        results[str(m)] = dict(
            hops=len(routes[0]),
            first=routes[0][0],
            last=routes[0][-1],
            unequalNativeFieldsBeforeProbe=diff,
        )
    assert set(probes) == results.keys()
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--after-load",
        action="store_true",
        help="Check the independent downstream pulse",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = (
        json.dumps(check_after_load() if args.after_load else check(), indent=2) + "\n"
    )
    dest = HERE / ("after-load-readings.json" if args.after_load else "readings.json")
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "All 16 matched downstream routes and bilateral observer clocks verified."
        if args.after_load
        else "All signed shell currents, covariance contrasts, received load and paid tasks verified."
    )
