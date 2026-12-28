"""Read source current and a separately identified free flight from the same journals."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
read = run_path(str(HERE.parent / "read.py"))
load, book = read["load"], read["book"]
after_source, payments = read["after_source"], read["payments"]
fresh_route = read["fresh_route"]


def audited_trace(row, start, order, cuts, early_donors, late_donors):
    sites = start
    region, boundary = cuts[8]
    gates = {v for _, v in boundary}
    catches = Counter()
    sources = {}
    pays = Counter()
    for name in order:
        tape = book(row["tapes"][name])
        dates = {int(h): clock for h, clock in row["starts"][name].items()}
        assert all(
            sites[h]["debit"] + sites[h]["credit"] == clock
            for h, clock in dates.items()
        )
        flow, tickets = payments(sites, tape)
        assert len(tickets) == flow.total()
        if name == "tasks":
            paid = Counter()
            for (u, v), n in flow.items():
                paid[u] += n
            assert paid == catches and paid.total() == 13
        else:
            assert all(u in region for u, _ in flow)
            before = read["inventory"](flow, gates)
            catches.update(before)
            pays.update(flow)
            if name == "probe":
                path = fresh_route(sites, tape, region)
                crossings = []
                for _, rim in cuts:
                    inward = sum(flow[v, u] for u, v in rim)
                    outward = sum(flow[u, v] for u, v in rim)
                    assert outward == 1 + inward
                    crossings.append(inward)
                assert before == Counter({path[-1][2][0]: 1})
            else:
                donors = early_donors if name == "early" else late_donors
                assert before.total() == donors.total()
                net = Counter()
                for (u, v), n in flow.items():
                    net[u] += n
                    net[v] -= n
                assert all(net[h] == donors[h] for h in region)
                sources[name] = [read["side_flux"](flow, rim) for _, rim in cuts[7:9]]
                assert sources[name] == [
                    sum(donors[h] for h in inner) for inner, _ in cuts[7:9]
                ]
        sites = after_source(sites, tape)
    z = [Q(a - b, 2) for a, b in zip(sources["early"], sources["late"], strict=True)]
    assert all(v.denominator == 1 for v in z)
    return path, list(map(int, z)), pays, crossings


def distribution(rows, key, domain):
    return Counter(key(r) for r in rows if domain(r))


def counts(rows, key):
    a = distribution(rows, key, lambda r: r["mode"] == "balanced")
    b = distribution(rows, key, lambda r: r["mode"] == "opposed")
    assert a.total() == b.total()
    n = a.total()
    return dict(
        balanced={str(k): v for k, v in sorted(a.items())},
        opposed={str(k): v for k, v in sorted(b.items())},
        totalVariation=str(
            Q(sum(abs(a[k] - b[k]) for k in a.keys() | b.keys()), 2 * n)
        ),
    )


def observations(rows):
    report = {}
    for name, key in {
        "catcher": lambda r: r["catch"],
        "hops": lambda r: r["hops"],
        "coreAndCatcher": lambda r: (r["z"][0], r["catch"]),
        "coreAndHops": lambda r: (r["z"][0], r["hops"]),
    }.items():
        report[name] = counts(rows, key)
    return report


def run(held):
    archive = load(HERE / ("held-books.json.gz" if held else "books.json.gz"))
    prior = load(HERE.parent / "books.json.gz")
    reports = {}
    all_rows = []
    source_library = (
        read["CUT"].parent
        / "transverse_survey/reciprocal_beams/boundary_range/free_return/source_records.py"
    )
    get_source = run_path(str(source_library))["source_archive"]
    for seed in (1499, 1500, 1503) if held else (1502, 1501):
        original = get_source(seed)
        cold = {int(h): row for h, row in original["sites"].items()}
        (sink,) = {h for row in cold.values() for h in row["near"] if h not in cold}
        cuts = list(read["rims"](cold, sink))[:9]
        outer = sorted(cuts[8][0] - cuts[7][0])[:4]
        rows = []
        examples = {}
        pair_counts = Counter()
        for m in range(16):
            start = after_source(
                cold, book(original["modes"]["location"]["runs"][str(m)]["words"])
            )
            bits = [start[h]["debit"] - start[h]["credit"] - 3 for h in (0, 2, 4, 6)]
            assert bits == [1 - ((m >> i) & 1) for i in range(4)]
            paths = {}
            paid = {}
            for mode in ("balanced", "opposed"):
                early = Counter({h: b for h, b in zip((0, 2, 4, 6), bits, strict=True)})
                late = Counter(
                    {h: 1 - b for h, b in zip((0, 2, 4, 6), bits, strict=True)}
                )
                for h, b in zip(outer, bits, strict=True):
                    n = 1 if mode == "balanced" else 2 * (1 - b)
                    early[h] = n
                    late[h] = 2 - n
                for when in ("during", "after"):
                    order = (
                        ("early", "probe", "late", "tasks")
                        if when == "during"
                        else ("early", "late", "probe", "tasks")
                    )
                    row = archive[f"{seed}/{m}/{mode}/{when}"]
                    if seed == 1502:
                        old = prior[f"{seed}/{m}/{mode}"]
                        slots = {int(h): w for h, w in old["windows"].items()}
                        old_early, old_late = read["streams"](
                            start, book(old["pulses"]), slots
                        )
                        assert old_early == book(row["tapes"]["early"])
                        if when == "after":
                            assert old_late == book(row["tapes"]["late"])
                    path, z, currents, crossings = audited_trace(
                        row, start, order, cuts, early, late
                    )
                    assert z[0] == sum(bits) - 2 and z[1] == (
                        z[0] if mode == "balanced" else -z[0]
                    )
                    paths[when, mode] = path
                    paid[when, mode] = currents
                    rows.append(
                        dict(
                            mask=m,
                            mode=mode,
                            when=when,
                            z=z,
                            hops=len(path),
                            catch=path[-1][2][0],
                            inwardCrossings=crossings,
                            last=path[-1],
                        )
                    )
            assert all(val == paid["after", "balanced"] for val in paid.values())
            assert paths["after", "balanced"] == paths["after", "opposed"]
            a, b = paths["during", "balanced"], paths["during", "opposed"]
            ap, bp = ([hop[2][0] for hop in x] for x in (a, b))
            difference = next(
                (k for k, (i, j) in enumerate(zip(ap, bp)) if i != j), None
            )
            # Forecast the first changed door from the earlier SOURCE books
            # and the reference flight alone. Its absolute initial door is
            # unnecessary: equal probe visits advance both switches equally.
            issues = {}
            for mode in ("balanced", "opposed"):
                early_words = book(
                    archive[f"{seed}/{m}/{mode}/during"]["tapes"]["early"]
                )
                issues[mode] = Counter(
                    {
                        h: sum((w & 7) < 3 for w in word)
                        for h, word in early_words.items()
                    }
                )
            predicted = None
            for i, (ticket, *_) in enumerate(a):
                home, side, _ordinal = ticket
                turn = (issues["opposed"][home] - issues["balanced"][home]) % 3
                if turn:
                    predicted = (i, (side + turn) % 3)
                    break
            if predicted is None:
                assert difference is None
            else:
                assert (
                    difference == predicted[0] and b[difference][0][1] == predicted[1]
                )
            if difference is None:
                assert ap == bp
            else:
                assert a[difference][1][0] == b[difference][1][0]
            pair_counts["differentRoutes"] += ap != bp
            pair_counts["differentCatcher"] += ap[-1] != bp[-1]
            pair_counts["differentHopCount"] += len(ap) != len(bp)
            pair_counts["matchedEarlyTotalDifferentCatcher"] += (
                m.bit_count() == 2 and ap[-1] != bp[-1]
            )
            if difference is not None and (not examples or m in (0, 5, 15)):
                examples[str(m)] = dict(
                    commonHops=difference,
                    firstDivergence=[a[difference], b[difference]],
                    last=[a[-1], b[-1]],
                    hops=[len(a), len(b)],
                )
        reports[str(seed)] = dict(
            paired=dict(pair_counts),
            previouslySelectedApertures={
                ",".join(map(str, aperture)): {
                    mode: sum(
                        r["catch"] in aperture
                        for r in rows
                        if r["mode"] == mode and r["when"] == "during"
                    )
                    for mode in ("balanced", "opposed")
                }
                for aperture in ((47, 93), (51,))
            },
            examples=examples,
            during=observations([r for r in rows if r["when"] == "during"]),
            after=observations([r for r in rows if r["when"] == "after"]),
        )
        all_rows.extend(dict(seed=seed, **r) for r in rows)
    assert len(archive) == len(all_rows) == 64 * len(reports)
    return dict(openings=reports, readouts=all_rows)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--held", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(args.held), indent=2) + "\n"
    path = HERE / ("held-readings.json" if args.held else "readings.json")
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "All source, motion and delivered-work continuations verified from endpoint books."
    )
