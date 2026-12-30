"""Join the priced source, dated first marked issue and independent work purchases."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FRAME = HERE.parent
GATES = FRAME.parent
METER = run_path(str(GATES / "matched" / "read.py"))
RULER = run_path(str(FRAME / "ruler.py"))
READ = run_path(str(GATES / "read.py"))
GEOMETRY = run_path(str(HERE / "geometry.py"))
load = METER["load"]


def collect():
    books = load(FRAME.parents[2] / "books.json.gz")
    assert books["14"] == books["18"]
    base = books["14"]
    roster = base["roster"]
    edges = set()
    rows = []
    counts = Counter()
    packed = load(GATES / "14-both-21.json.gz")
    late = load(GATES.parent / "14-both-39.json.gz")
    for gate in (21, 39):
        work = load(FRAME / f"five-{gate}.json.gz")
        meters = load(GATES / "matched" / f"meter-{gate}-14.json.gz")
        signals = load(GATES / "matched" / f"gate-{gate}-14.json.gz")
        assert len(work) == 32 and work.keys() == signals.keys() == meters.keys()
        for key in work:
            guide, occ, funding, flight = key.split("/")
            case = base["trials"][guide][occ]
            c, p, y, f, o = case["members"]
            homes = work[key]["members"]
            assert homes == [y, f, o, p, case["clocks"][str(o)]]
            trial = case["runs"][funding + "/" + flight]
            table, (kmarks, fmarks), _ = METER["catalog"](trial, roster, case)
            _, _, paired, issues = table
            if gate == 21:
                edges.update(tuple(sorted((a[0], b[0]))) for a, b in paired.items())
            # Reuse the independently acquired standardized query here only to
            # locate a matched *arrival cut* and the disposable source bid.
            standard = signals[key]
            standard_events, _ = METER["ECHO"]["shot"](
                table,
                standard["ordinary"],
                trial,
                (y, f, o),
                (kmarks, fmarks),
                gate,
                "both",
            )
            quotes = meters[key]["source"]
            assert all(not report for report in quotes[:-1]) and len(quotes[-1]) == 1
            METER["ticket"](quotes[-1][0], c, roster)
            price = len(quotes) - 1
            assert price == 2 - int(occ)
            assert standard_events[1] == (y, standard["request"])
            assert standard["cut"][str(y)] >= standard["request"]
            if gate == 21:
                for sender, recipient in ((y, o), (o, y)):
                    for a in issues[sender]:
                        arrival = paired[a]
                        if arrival[0] != recipient:
                            continue
                        at_y, at_o = (a, arrival) if sender == y else (arrival, a)
                        gap = bisect_left(fmarks, at_y) - bisect_left(kmarks, at_o)
                        counts[sender == y, 1 + gap == price] += 1
            # Restore the independent original mark for the natural exit. Its
            # payload can differ from that of the standardized query.
            if gate == 21:
                marked = READ["restore"](trial["words"], packed[key])
            else:
                marked = late[key]
            for arm in (marked, standard["ordinary"]):
                assert arm.keys() == trial["words"].keys()
                for home, tape in arm.items():
                    assert bytes.fromhex(tape).translate(
                        METER["DOORS"]
                    ) == bytes.fromhex(trial["words"][home]).translate(METER["DOORS"])
            events, dates = METER["ECHO"]["shot"](
                table, marked, trial, (y, f, o), (kmarks, fmarks), gate, "both"
            )
            assert events == standard_events
            date_k, _, date_f, destination, direct_date, date_k_end = dates
            visit = work[key]
            first = (y, visit["issue"])
            arrival = paired[first]

            def word(event):
                home, index = event
                page = bytes.fromhex(trial["prior"][str(home)] + marked[str(home)])
                return page[index - 1]

            assert first == next(t for t in issues[y] if word(t) & 128)
            assert arrival[0] == destination and paired[events[2]] == events[3]
            assert date_f == bisect_left(fmarks, first) and date_k == bisect_left(
                kmarks, events[0]
            )
            assert word(first) // 8 == word(arrival) // 8 >= 16
            assert roster[str(y)]["doors"][word(first) % 8] == destination
            assert roster[str(destination)]["incoming"][word(arrival) % 8 - 3] == y
            end = sum(visit["cut"])
            assert visit["local"][str(y)][1:] == visit["cut"] and first[1] <= end
            assert all(word((y, j)) % 8 < 3 for j in range(first[1] + 1, end + 1))
            ranges = RULER["B"]["calibrate"](visit, homes, roster)
            dest = {f: "F", o: "O", p: "P"}[destination]
            rows.append(
                dict(
                    guide=guide,
                    gate=gate,
                    funding=funding,
                    flight=flight,
                    price=price,
                    dest=dest,
                    date=date_f,
                    direct=direct_date,
                    returned=date_k_end,
                    homes=homes,
                    ranges=ranges,
                )
            )
    assert counts == {(True, True): 234, (False, True): 3796, (False, False): 12}
    return rows, edges


def compare(rows):
    calibration = [
        r
        for r in rows
        if (r["gate"], r["guide"], r["funding"], r["flight"])
        == (21, "ring", "222", "long")
    ]

    def gap(r):
        return r["direct"] - r["returned"]

    decoder = {gap(r): r["price"] for r in calibration}
    assert decoder == {1: 2, 0: 1}
    assert len(rows) - len(calibration) == 62
    assert all(decoder[gap(r)] == r["price"] for r in rows)
    assert sum(1 + r["date"] - r["returned"] != r["price"] for r in rows) == 6

    distinguishable = defaultdict(set)
    for r in rows:
        setting = (r["gate"], r["guide"], r["funding"])
        distinguishable[setting, r["price"]].add(r["dest"])
    settings = {setting for setting, price in distinguishable}
    assert len(settings) == 8
    assert all(len(values) == 1 for values in distinguishable.values())
    bits = sum(distinguishable[s, 1] != distinguishable[s, 2] for s in settings)
    assert Q(bits, len(settings)) == Q(3, 8)

    ctl = [
        r for r in rows if (r["gate"], r["guide"], r["funding"]) == (21, "ring", "233")
    ]
    assert len(ctl) == 8
    for r in ctl:
        _, f, o, _, _ = r["homes"]
        assert (r["date"], r["dest"], r["ranges"][96][f, o]) == (25, "F", Q(71, 72))
        assert r["direct"] == 25 and r["returned"] == 26 - r["price"]

    print("Source bids decoded from the signed return on 62/62 held marked runs.")
    print(
        "234/234 ordinary Y→O payments decode the enrolled bid class;",
        "12 of 3,808 reverse-direction payments fail.",
    )
    print(
        "Mean source information at known setting: first exit 3/8 bit, dated return 1 bit."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows, edges = collect()
    compare(rows)
    GEOMETRY["check"](rows, edges)
